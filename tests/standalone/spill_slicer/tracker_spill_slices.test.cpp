#define BOOST_TEST_MODULE tracker_spill_slices
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <processes/tracker/spill_slicer/make_spill_slices.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

// The algorithm of sand::tracker::spill_slicer, make_spill_slices(), on stores of constructed hits. No ufw context is
// needed: neither the insertions into the store nor key() resolve a key.

using sand::tracker::make_spill_slices;
using sand::tracker::tracker_hits;

namespace {

  /// A store with one hit per crossing interval [earliest, latest], in the order given
  tracker_hits make_store(const std::vector<std::pair<double, double>>& intervals) {
    tracker_hits store;
    for (auto const& [earliest, latest] : intervals) {
      sand::reco::timerange const crossing(0.5 * (earliest + latest), earliest, latest);
      store.push_back(sand::tracker::wire_hit(0, sand::channel_id{}, latest, crossing));
    }
    return store;
  }

  /// The positions in the store of the hits of a slice
  std::vector<std::size_t> positions(const sand::tracker::spill_slice& slice) {
    std::vector<std::size_t> result;
    for (auto const& key : slice.hits) {
      result.push_back(key.get());
    }
    return result;
  }

  void check_interval(const sand::tracker::spill_slice& slice, double earliest, double latest) {
    BOOST_TEST(slice.interval.earliest() == earliest);
    BOOST_TEST(slice.interval.latest() == latest);
    BOOST_TEST(slice.interval.best() == 0.5 * (earliest + latest));
  }

  void check_hits(const sand::tracker::spill_slice& slice, const std::vector<std::size_t>& expected) {
    BOOST_TEST(positions(slice) == expected, boost::test_tools::per_element());
  }

} // namespace

BOOST_AUTO_TEST_CASE(empty_store_gives_no_slice) { BOOST_TEST(make_spill_slices(tracker_hits{}, 25.).empty()); }

BOOST_AUTO_TEST_CASE(one_hit_gives_one_slice_with_its_interval) {
  auto const slices = make_spill_slices(make_store({{100., 400.}}), 0.);
  BOOST_TEST_REQUIRE(slices.size() == 1u);
  check_interval(slices[0], 100., 400.);
  check_hits(slices[0], {0});
}

BOOST_AUTO_TEST_CASE(overlapping_hits_share_a_slice) {
  // A chain: each interval overlaps the previous one only
  auto const slices = make_spill_slices(make_store({{0., 100.}, {50., 150.}, {140., 300.}}), 0.);
  BOOST_TEST_REQUIRE(slices.size() == 1u);
  check_interval(slices[0], 0., 300.);
  check_hits(slices[0], {0, 1, 2});
}

BOOST_AUTO_TEST_CASE(short_hit_inside_a_long_slice) {
  // The best time of the second hit (15) is before that of the slice (250): distance() swaps the two intervals. The hit
  // joins, and does not shorten the slice: the hit at 510 starts 10 ns after its end
  auto const slices = make_spill_slices(make_store({{0., 500.}, {10., 20.}, {510., 600.}, {700., 710.}}), 25.);
  BOOST_TEST_REQUIRE(slices.size() == 2u);
  check_interval(slices[0], 0., 600.);
  check_hits(slices[0], {0, 1, 2});
  check_interval(slices[1], 700., 710.);
  check_hits(slices[1], {3});
}

BOOST_AUTO_TEST_CASE(touching_hits_share_a_slice_with_zero_margin) {
  auto const slices = make_spill_slices(make_store({{0., 100.}, {100., 200.}}), 0.);
  BOOST_TEST_REQUIRE(slices.size() == 1u);
  check_interval(slices[0], 0., 200.);
}

BOOST_AUTO_TEST_CASE(gap_versus_margin) {
  auto const store = make_store({{0., 100.}, {110., 200.}});
  BOOST_TEST(make_spill_slices(store, std::nextafter(10., 11.)).size() == 1u); // gap just below the margin
  BOOST_TEST(make_spill_slices(store, 10.).size() == 1u);                      // gap equal to the margin
  BOOST_TEST(make_spill_slices(store, std::nextafter(10., 9.)).size() == 2u);  // gap just above the margin
}

BOOST_AUTO_TEST_CASE(equal_starts_are_ordered_by_position_in_the_store) {
  auto const slices = make_spill_slices(make_store({{50., 80.}, {50., 60.}, {50., 70.}, {10., 20.}}), 0.);
  BOOST_TEST_REQUIRE(slices.size() == 2u);
  check_hits(slices[0], {3});
  check_interval(slices[1], 50., 80.);
  check_hits(slices[1], {0, 1, 2});
}

BOOST_AUTO_TEST_CASE(slices_do_not_depend_on_the_order_of_the_store) {
  std::vector<std::pair<double, double>> const intervals{{0., 100.},   {50., 150.},  {60., 120.}, {300., 400.},
                                                         {320., 330.}, {900., 950.}, {960., 999.}};
  auto const slices   = make_spill_slices(make_store(intervals), 15.);
  auto const reversed = make_spill_slices(make_store({intervals.rbegin(), intervals.rend()}), 15.);
  BOOST_TEST_REQUIRE(slices.size() == 3u);
  BOOST_TEST_REQUIRE(reversed.size() == slices.size());
  for (std::size_t i = 0; i < slices.size(); ++i) {
    check_interval(reversed[i], slices[i].interval.earliest(), slices[i].interval.latest());
    auto expected = positions(slices[i]);
    for (auto& position : expected) {
      position = intervals.size() - 1 - position;
    }
    check_hits(reversed[i], expected);
  }
}

BOOST_AUTO_TEST_CASE(every_hit_is_in_exactly_one_slice) {
  std::vector<std::pair<double, double>> intervals;
  for (int i = 0; i < 200; ++i) {
    double const earliest = std::fmod(37. * i * i + 11. * i, 50000.);
    intervals.emplace_back(earliest, earliest + 30. + std::fmod(13. * i, 120.));
  }
  auto const store = make_store(intervals);
  for (double margin : {0., 10., 25., 50., 100.}) {
    auto const slices = make_spill_slices(store, margin);
    BOOST_TEST(slices.size() > 1u);
    std::vector<int> seen(store.size(), 0);
    for (std::size_t i = 0; i < slices.size(); ++i) {
      BOOST_TEST(!slices[i].hits.empty());
      BOOST_TEST((i == 0 || slices[i].interval.earliest() - slices[i - 1].interval.latest() > margin));
      for (std::size_t position : positions(slices[i])) {
        ++seen[position];
        BOOST_TEST(slices[i].interval.contains(store[position].crossing_interval()));
      }
    }
    BOOST_TEST(std::all_of(seen.begin(), seen.end(), [](int n) { return n == 1; }));
  }
}

FIX_TEST_EXIT
