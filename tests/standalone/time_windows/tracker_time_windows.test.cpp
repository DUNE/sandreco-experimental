#define BOOST_TEST_MODULE tracker_time_windows
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <common/timeslicer.h>
#include <time_windows/timed_hit.hpp>
#include <time_windows/time_windows.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

// The time windows library (sand_tracker_time_windows): the algorithm of sand::tracker::spill_slicer
// (make_time_windows()), the time order of the store and the hits of each window for the consumers of the windows, on
// stores of constructed hits, and the two time tests. No ufw context is needed: neither the insertions into the store
// nor key() resolve a key.

using sand::tracker::hits_per_window;
using sand::tracker::make_time_windows;
using sand::tracker::time_ordered_hits;
using sand::tracker::tracker_hits;
using sand::tracker::tracker_hits_index;

namespace {

  constexpr double inf = std::numeric_limits<double>::infinity();

  /// A hit with the crossing interval [earliest, latest] and best its midpoint, or `best` if given
  sand::tracker::wire_hit make_hit(double earliest, double latest,
                                   double best = std::numeric_limits<double>::quiet_NaN()) {
    double const b = std::isnan(best) ? earliest + (latest - earliest) / 2. : best;
    return sand::tracker::wire_hit(0, sand::channel_id{}, latest, sand::reco::timerange(b, earliest, latest));
  }

  /// A store with one hit per interval, in the order given
  tracker_hits make_store(const std::vector<std::pair<double, double>>& intervals) {
    tracker_hits store;
    for (auto const& [e, l] : intervals) {
      store.push_back(make_hit(e, l));
    }
    return store;
  }

  /// The positions of a vector of keys
  std::vector<std::size_t> positions(const std::vector<tracker_hits_index>& keys) {
    std::vector<std::size_t> p;
    for (auto const& k : keys) {
      p.push_back(k.get());
    }
    return p;
  }

  /// The windows as the product of the slicer
  sand::reco::timeranges to_timeranges(const std::vector<sand::reco::timerange>& w) {
    sand::reco::timeranges r;
    r.assign(w.begin(), w.end());
    return r;
  }

  /// Upper bound of a window ending with a hit that ends at `latest`
  double after(double latest) { return std::nextafter(latest, inf); }

} // namespace

BOOST_AUTO_TEST_CASE(empty_store_gives_no_window) {
  tracker_hits const store;
  BOOST_TEST(make_time_windows(store, 25., 1).empty());
  BOOST_TEST(time_ordered_hits(store).empty());
  BOOST_TEST(hits_per_window(store, sand::reco::timeranges{}).empty());
}

BOOST_AUTO_TEST_CASE(single_hit_gives_one_window_with_its_interval) {
  auto const store = make_store({{100., 400.}});
  auto const w     = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 1u);
  BOOST_TEST(w[0].earliest() == 100.);
  BOOST_TEST(w[0].latest() == after(400.)); // half-open: the end of the hit is inside
  BOOST_TEST(w[0].best() == 250.);
  auto const keys = hits_per_window(store, to_timeranges(w));
  BOOST_TEST_REQUIRE(keys.size() == 1u);
  BOOST_TEST(positions(keys[0]) == std::vector<std::size_t>{0}, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(overlapping_intervals_merge) {
  // A chain: each interval overlaps the previous one only
  auto const store = make_store({{0., 100.}, {50., 150.}, {140., 300.}});
  auto const w     = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 1u);
  BOOST_TEST(w[0].earliest() == 0.);
  BOOST_TEST(w[0].latest() == after(300.));
  BOOST_TEST(w[0].best() == 100.); // median of 50, 100, 220
}

BOOST_AUTO_TEST_CASE(end_of_window_is_the_largest_end_of_its_hits) {
  // The long first interval keeps the window open past the end of the short ones
  auto const store = make_store({{0., 500.}, {10., 20.}, {400., 450.}, {510., 600.}, {700., 710.}});
  auto const w     = make_time_windows(store, 25., 1);
  BOOST_TEST_REQUIRE(w.size() == 2u);
  BOOST_TEST(w[0].earliest() == 0.);
  BOOST_TEST(w[0].latest() == after(600.)); // 510 starts 10 ns after 500
  BOOST_TEST(w[1].earliest() == 700.);
  BOOST_TEST(w[1].latest() == after(710.));
}

BOOST_AUTO_TEST_CASE(touching_intervals_merge_with_zero_margin) {
  auto const w = make_time_windows(make_store({{0., 100.}, {100., 200.}}), 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 1u);
  BOOST_TEST(w[0].latest() == after(200.));
}

BOOST_AUTO_TEST_CASE(separate_intervals_give_separate_windows) {
  auto const store = make_store({{200., 300.}, {0., 100.}}); // not in time order in the store
  auto const w     = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 2u);
  BOOST_TEST(w[0].earliest() == 0.);
  BOOST_TEST(w[0].latest() == after(100.));
  BOOST_TEST(w[0].best() == 50.);
  BOOST_TEST(w[1].earliest() == 200.);
  BOOST_TEST(w[1].latest() == after(300.));
  BOOST_TEST(w[1].best() == 250.);
  auto const keys = hits_per_window(store, to_timeranges(w));
  BOOST_TEST_REQUIRE(keys.size() == 2u);
  BOOST_TEST(positions(keys[0]) == std::vector<std::size_t>{1}, boost::test_tools::per_element());
  BOOST_TEST(positions(keys[1]) == std::vector<std::size_t>{0}, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(gap_versus_margin) {
  // Gap of 10 ns between the end of the first interval and the start of the second
  auto const store = make_store({{0., 100.}, {110., 200.}});
  BOOST_TEST(make_time_windows(store, 25., 1).size() == 1u);                     // gap smaller than the margin
  BOOST_TEST(make_time_windows(store, 10., 1).size() == 1u);                     // gap equal to the margin joins
  BOOST_TEST(make_time_windows(store, std::nextafter(10., 0.), 1).size() == 2u); // gap just above the margin
  BOOST_TEST(make_time_windows(store, 5., 1).size() == 2u);                      // gap larger than the margin
  BOOST_TEST(make_time_windows(store, 0., 1).size() == 2u);
}

BOOST_AUTO_TEST_CASE(windows_are_ordered_and_disjoint) {
  auto const store = make_store({{0., 10.}, {10.5, 20.}, {20.25, 30.}, {31., 40.}, {100., 100.}});
  auto const w     = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 5u);
  for (std::size_t i = 1; i < w.size(); ++i) {
    BOOST_TEST(w[i - 1].latest() <= w[i].earliest());
    BOOST_TEST(w[i - 1].best() < w[i].best());
  }
  // A hit with a zero-width interval is in its window [t, nextafter(t))
  BOOST_TEST(w[4].earliest() == 100.);
  BOOST_TEST(w[4].latest() == after(100.));
}

BOOST_AUTO_TEST_CASE(best_is_the_median_of_the_best_times) {
  // Even number of hits: midpoint of the two central best times
  tracker_hits store;
  store.push_back(make_hit(0., 100., 10.));
  store.push_back(make_hit(0., 100., 30.));
  auto w = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 1u);
  BOOST_TEST(w[0].best() == 20.);
  // Odd number: the central one, insensitive to an outlier
  store.push_back(make_hit(0., 100., 95.));
  w = make_time_windows(store, 0., 1);
  BOOST_TEST(w[0].best() == 30.);
}

BOOST_AUTO_TEST_CASE(identical_times_are_ordered_by_key) {
  // Same start, different ends: the order is by position in the store
  auto const store = make_store({{50., 80.}, {50., 60.}, {50., 70.}, {10., 20.}});
  auto const refs  = time_ordered_hits(store);
  std::vector<std::size_t> order;
  for (auto const& r : refs) {
    order.push_back(r.position());
    BOOST_TEST(r.t() == store[r.position()].crossing_interval().earliest());
  }
  BOOST_TEST(order == (std::vector<std::size_t>{3, 0, 1, 2}), boost::test_tools::per_element());
  auto const w = make_time_windows(store, 0., 1);
  BOOST_TEST_REQUIRE(w.size() == 2u);
  auto const keys = hits_per_window(store, to_timeranges(w));
  BOOST_TEST(positions(keys[1]) == (std::vector<std::size_t>{0, 1, 2}), boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(windows_do_not_depend_on_the_order_of_the_store) {
  std::vector<std::pair<double, double>> intervals{{0., 100.},   {50., 150.},  {50., 120.}, {300., 400.},
                                                   {320., 330.}, {900., 950.}, {960., 999.}};
  auto const reference = make_time_windows(make_store(intervals), 15., 1);
  std::vector<std::pair<double, double>> reversed(intervals.rbegin(), intervals.rend());
  auto const w = make_time_windows(make_store(reversed), 15., 1);
  BOOST_TEST_REQUIRE(w.size() == reference.size());
  for (std::size_t i = 0; i < w.size(); ++i) {
    BOOST_TEST(w[i].earliest() == reference[i].earliest());
    BOOST_TEST(w[i].best() == reference[i].best());
    BOOST_TEST(w[i].latest() == reference[i].latest());
  }
}

BOOST_AUTO_TEST_CASE(min_hits_drops_small_windows) {
  auto const store = make_store({{0., 10.}, {5., 15.}, {100., 110.}, {200., 210.}, {205., 215.}, {208., 220.}});
  auto const all   = make_time_windows(store, 0., 1);
  BOOST_TEST(all.size() == 3u);
  auto const w = make_time_windows(store, 0., 2);
  BOOST_TEST_REQUIRE(w.size() == 2u);
  BOOST_TEST(w[0].earliest() == 0.);
  BOOST_TEST(w[1].earliest() == 200.);
  BOOST_TEST(make_time_windows(store, 0., 4).empty());
  // The hit of the dropped window is in none
  auto const keys = hits_per_window(store, to_timeranges(w));
  BOOST_TEST_REQUIRE(keys.size() == 2u);
  BOOST_TEST(positions(keys[0]) == (std::vector<std::size_t>{0, 1}), boost::test_tools::per_element());
  BOOST_TEST(positions(keys[1]) == (std::vector<std::size_t>{3, 4, 5}), boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(every_hit_is_in_exactly_one_window) {
  std::vector<std::pair<double, double>> intervals;
  for (int i = 0; i < 200; ++i) {
    double const e = std::fmod(37. * i * i + 11. * i, 5000.);
    intervals.emplace_back(e, e + 30. + std::fmod(13. * i, 120.));
  }
  auto const store = make_store(intervals);
  for (double margin : {0., 10., 25., 50., 100.}) {
    auto const w    = make_time_windows(store, margin, 1);
    auto const keys = hits_per_window(store, to_timeranges(w));
    BOOST_TEST_REQUIRE(keys.size() == w.size());
    std::vector<int> seen(store.size(), 0);
    for (std::size_t i = 0; i < keys.size(); ++i) {
      BOOST_TEST(!keys[i].empty());
      for (auto const& k : keys[i]) {
        ++seen[k.get()];
        // the hit starts in its window, and its whole interval is inside it
        auto const t = store[k.get()].crossing_interval();
        BOOST_TEST(w[i].earliest() <= t.earliest());
        BOOST_TEST(t.latest() < w[i].latest());
      }
      // keys in time order
      for (std::size_t j = 1; j < keys[i].size(); ++j) {
        BOOST_TEST(store[keys[i][j - 1].get()].crossing_interval().earliest()
                   <= store[keys[i][j].get()].crossing_interval().earliest());
      }
    }
    for (auto s : seen) {
      BOOST_TEST(s == 1);
    }
  }
}

BOOST_AUTO_TEST_CASE(timed_hit_is_time_ordered_for_the_timeslicer) {
  BOOST_TEST(sand::reco::is_time_ordered<sand::tracker::timed_hit>);
  auto const store = make_store({{10., 30.}, {0., 5.}});
  auto const refs  = time_ordered_hits(store);
  BOOST_TEST_REQUIRE(refs.size() == 2u);
  BOOST_TEST(refs[0].t() == 0.);
  BOOST_TEST(refs[0].key() == store.key(1));
  BOOST_TEST(refs[1].t() == 10.);
  BOOST_TEST(refs[1].key() == store.key(0));
}

BOOST_AUTO_TEST_CASE(hits_per_window_keeps_one_entry_per_window) {
  // Hand-made windows: the second has no hit, a hit starting at the upper bound of a window is not in it
  auto const store = make_store({{0., 50.}, {100., 120.}, {500., 510.}});
  sand::reco::timeranges windows;
  windows.emplace_back(50., 0., 100.);
  windows.emplace_back(250., 200., 300.);
  windows.emplace_back(550., 500., 600.);
  auto const keys = hits_per_window(store, windows);
  BOOST_TEST_REQUIRE(keys.size() == 3u);
  BOOST_TEST(positions(keys[0]) == std::vector<std::size_t>{0}, boost::test_tools::per_element());
  BOOST_TEST(keys[1].empty());
  BOOST_TEST(positions(keys[2]) == std::vector<std::size_t>{2}, boost::test_tools::per_element());
  // No hits
  auto const none = hits_per_window(tracker_hits{}, windows);
  BOOST_TEST(none.size() == 3u);
  for (auto const& k : none) {
    BOOST_TEST(k.empty());
  }
}

BOOST_AUTO_TEST_CASE(hits_per_window_rejects_invalid_windows) {
  auto const store = make_store({{0., 50.}});
  sand::reco::timeranges overlapping;
  overlapping.emplace_back(50., 0., 100.);
  overlapping.emplace_back(150., 99., 200.);
  BOOST_CHECK_THROW(hits_per_window(store, overlapping), ufw::exception);
  sand::reco::timeranges unordered;
  unordered.emplace_back(250., 200., 300.);
  unordered.emplace_back(50., 0., 100.);
  BOOST_CHECK_THROW(hits_per_window(store, unordered), ufw::exception);
  sand::reco::timeranges empty_window;
  empty_window.emplace_back(10., 10., 10.);
  BOOST_CHECK_THROW(hits_per_window(store, empty_window), ufw::exception);
  BOOST_CHECK_THROW(hits_per_window(store, to_timeranges({sand::reco::timerange()})), ufw::exception);
}

// The time test of the seeds against their window: the window [earliest, latest) is half-open, a NaN time fails
BOOST_AUTO_TEST_CASE(half_open_interval) {
  using sand::tracker::in_half_open_interval;
  BOOST_TEST(in_half_open_interval(90., 100., 500., 10.));
  BOOST_TEST(!in_half_open_interval(std::nextafter(90., 0.), 100., 500., 10.));
  BOOST_TEST(in_half_open_interval(std::nextafter(510., 0.), 100., 500., 10.));
  BOOST_TEST(!in_half_open_interval(510., 100., 500., 10.)); // half-open, as the window
  BOOST_TEST(in_half_open_interval(100., 100., 500., 0.));
  BOOST_TEST(!in_half_open_interval(500., 100., 500., 0.));
  BOOST_TEST(!in_half_open_interval(std::numeric_limits<double>::quiet_NaN(), 100., 500., 10.));
}

// The time gate of the track finding on the crossing interval of a hit: both ends included, a NaN time fails
BOOST_AUTO_TEST_CASE(closed_interval) {
  using sand::tracker::in_closed_interval;
  double const earliest = 100., latest = 340., tolerance = 10.;
  BOOST_TEST(in_closed_interval(90., earliest, latest, tolerance));
  BOOST_TEST(!in_closed_interval(std::nextafter(90., 0.), earliest, latest, tolerance));
  BOOST_TEST(in_closed_interval(350., earliest, latest, tolerance));
  BOOST_TEST(!in_closed_interval(std::nextafter(350., 1000.), earliest, latest, tolerance));
  BOOST_TEST(in_closed_interval(200., earliest, latest, 0.));
  BOOST_TEST(!in_closed_interval(std::numeric_limits<double>::quiet_NaN(), earliest, latest, tolerance));
}

FIX_TEST_EXIT
