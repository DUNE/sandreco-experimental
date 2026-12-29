#define BOOST_TEST_MODULE seed_finder_space_points
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <space_points.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <random>
#include <vector>

// The points of a station (space_points.hpp) on constructed wires, where the crossing is known.

using sand::tracker::build_space_points;
using sand::tracker::space_point;
using sand::tracker::time_overlap;
using sand::tracker::kalman::located_hit;
using wire = sand::geoinfo::tracker_info::wire;

namespace {

  constexpr double s_stereo                 = 5. * M_PI / 180.;
  const std::array<double, 3> s_view_angles = {0., -s_stereo, s_stereo};
  constexpr double s_pitch                  = 20.;   // [mm]
  constexpr double s_radius                 = 11.18; // [mm]
  constexpr double s_half_length            = 1600.; // [mm]
  constexpr double s_plane_distance         = 10.;   // between the views of a station [mm]
  constexpr double s_time_tolerance         = 10.;   // [ns]
  constexpr double s_max_chi2               = 9.;
  constexpr double s_drift                  = 230.; // length of the interval of times of a hit [ns]
  constexpr double s_rounding               = 1e-9; // [mm]

  /// Hits on constructed wires. A wire is on the line n . (x, y) = coordinate of its view.
  class constructed_hits {
   public:
    /// A hit on a new wire, not adjacent to any other
    const wire& add(std::size_t station, std::size_t view, double coordinate, double latest = 0.) {
      double const ux = std::cos(s_view_angles[view]), uy = std::sin(s_view_angles[view]);
      double const x = -uy * coordinate, y = ux * coordinate;
      double const z = 100. * station + s_plane_distance * view;
      auto& w        = m_wires.emplace_back();
      w.head         = {x - s_half_length * ux, y - s_half_length * uy, z};
      w.tail         = {x + s_half_length * ux, y + s_half_length * uy, z};
      w.max_radius   = s_radius;
      add_on(w, station, view, m_wires.size(), latest);
      return w;
    }

    /// A hit on a new wire, next to another one in the direction of the coordinate
    const wire& add_next_to(const wire& other, std::size_t station, std::size_t view, double coordinate,
                            double latest = 0.) {
      auto const& w = add(station, view, coordinate, latest);
      w.adjacent_wires.push_back(&other);
      other.adjacent_wires.push_back(&w);
      return w;
    }

    /// The hits of a particle that crosses a station in (x, y), one wire for each view
    void add_particle(std::size_t station, double x, double y, std::vector<std::size_t> const& views,
                      double latest = 0.) {
      for (auto view : views) {
        add(station, view, coordinate(view, x, y), latest);
      }
    }

    static double coordinate(std::size_t view, double x, double y) {
      return -std::sin(s_view_angles[view]) * x + std::cos(s_view_angles[view]) * y;
    }

    std::vector<located_hit> hits;

   private:
    void add_on(const wire& w, std::size_t station, std::size_t view, std::size_t wire_index, double latest) {
      sand::reco::timerange const interval(latest - 0.5 * s_drift, latest - s_drift, latest);
      hits.push_back({hits.size(),
                      &w,
                      {0.05, 200., 3.5, 0.},
                      latest,
                      interval,
                      {station, view, view, 3 * station + view, wire_index}});
    }

    std::deque<wire> m_wires; // does not move its elements
  };

  std::vector<space_point> points_of(const constructed_hits& in) {
    return build_space_points(in.hits, s_time_tolerance, s_max_chi2);
  }

  void check_position(const space_point& point, double x, double y) {
    BOOST_TEST(std::abs(point.position.x() - x) < s_rounding);
    BOOST_TEST(std::abs(point.position.y() - y) < s_rounding);
  }

} // namespace

BOOST_AUTO_TEST_CASE(overlap_of_intervals) {
  time_overlap const first(sand::reco::timerange(50., 0., 100.));
  time_overlap const second(sand::reco::timerange(150., 105., 200.));
  BOOST_TEST(overlap(first, second).exists(5.)); // 5 ns apart: the limit is included
  BOOST_TEST(!overlap(first, second).exists(4.9));
  BOOST_TEST(time_overlap().exists(0.));
  // Three intervals that overlap in pairs always overlap together; the third one here is far from the first
  time_overlap const third(sand::reco::timerange(250., 195., 300.));
  BOOST_TEST(overlap(second, third).exists(0.));
  BOOST_TEST(!overlap(overlap(first, second), third).exists(10.));
}

BOOST_AUTO_TEST_CASE(three_views_cross_in_the_point_of_the_particle) {
  constructed_hits in;
  in.add_particle(3, -700., 120., {0, 1, 2});
  auto const points = points_of(in);
  BOOST_TEST_REQUIRE(points.size() == 1u); // and no point of two views
  auto const& p = points.front();
  BOOST_TEST(p.station == 3u);
  BOOST_TEST(p.first_hits.size() == 3u);
  check_position(p, -700., 120.);
  BOOST_TEST(p.position.z() == 310.);
  BOOST_TEST(p.chi2 < s_rounding);
  // The normal matrix of views at 0 and +-a is diagonal: 2 sin^2 a and 1 + 2 cos^2 a, over the variance of a view
  double const variance = std::pow(2. * s_radius, 2) / 12.;
  double const s2 = std::pow(std::sin(s_stereo), 2), c2 = 1. - s2;
  BOOST_TEST(p.covariance(0, 0) == variance / (2. * s2), boost::test_tools::tolerance(1e-12));
  BOOST_TEST(p.covariance(1, 1) == variance / (1. + 2. * c2), boost::test_tools::tolerance(1e-12));
}

BOOST_AUTO_TEST_CASE(a_missing_view_gives_a_point_of_two) {
  constructed_hits in;
  in.add_particle(0, 300., 50., {0, 2});
  auto const points = points_of(in);
  BOOST_TEST_REQUIRE(points.size() == 1u);
  BOOST_TEST(points.front().first_hits.size() == 2u);
  check_position(points.front(), 300., 50.);
  BOOST_TEST(points.front().position.z() == 10.);
}

BOOST_AUTO_TEST_CASE(two_views_only_for_the_groups_left_out) {
  constructed_hits in;
  in.add_particle(0, -400., 0., {0, 1, 2});
  in.add_particle(0, -300., 100., {0, 1});
  auto const points = points_of(in);
  BOOST_TEST_REQUIRE(points.size() == 2u);
  BOOST_TEST(points[0].first_hits.size() == 3u);
  check_position(points[0], -400., 0.);
  BOOST_TEST(points[1].first_hits.size() == 2u);
  check_position(points[1], -300., 100.);
}

BOOST_AUTO_TEST_CASE(views_that_do_not_cross_in_a_point) {
  constructed_hits in;
  in.add_particle(0, 0., 0., {0, 1});
  in.add(0, 2, 100.);
  // Three pairs, no point of three views
  auto const points = points_of(in);
  BOOST_TEST(points.size() == 3u);
  for (auto const& p : points) {
    BOOST_TEST(p.first_hits.size() == 2u);
  }
}

BOOST_AUTO_TEST_CASE(hits_without_a_common_time) {
  constructed_hits in;
  in.add_particle(0, 0., 0., {0, 1});
  in.add_particle(0, 0., 0., {2}, s_drift + s_time_tolerance + 1.);
  auto const points = points_of(in);
  BOOST_TEST_REQUIRE(points.size() == 1u); // the two views at the same time
  BOOST_TEST(points.front().first_hits.size() == 2u);
  // Within the tolerance, the three views make a point
  constructed_hits close;
  close.add_particle(0, 0., 0., {0, 1});
  close.add_particle(0, 0., 0., {2}, s_drift + s_time_tolerance - 1.);
  BOOST_TEST_REQUIRE(points_of(close).size() == 1u);
  BOOST_TEST(points_of(close).front().first_hits.size() == 3u);
}

BOOST_AUTO_TEST_CASE(adjacent_wires_make_one_group) {
  // View 0 has two adjacent wires, the second one with the earlier signal
  constructed_hits in;
  in.add_particle(0, 0., 10., {1, 2}, 50.);
  auto const& first = in.add(0, 0, 0., 40.);
  in.add_next_to(first, 0, 0, s_pitch, 20.);
  auto const points = points_of(in);
  BOOST_TEST_REQUIRE(points.size() == 1u);
  check_position(points.front(), 0., 10.); // the middle of the two wires
  BOOST_TEST(points.front().first_hits.front()->tdc == 20.);
  // The same wires without a common time are two groups, and only one of them is at the time of the other views
  constructed_hits apart;
  apart.add_particle(0, 0., 0., {1, 2}, 50.);
  auto const& other = apart.add(0, 0, 0., 40.);
  apart.add_next_to(other, 0, 0, s_pitch, 1000.);
  BOOST_TEST_REQUIRE(points_of(apart).size() == 1u);
  check_position(points_of(apart).front(), 0., 0.);
}

BOOST_AUTO_TEST_CASE(the_order_of_the_hits_does_not_matter) {
  constructed_hits in;
  for (std::size_t station : {0, 1}) {
    in.add_particle(station, -400., 3., {0, 1, 2}, 30.);
    in.add_particle(station, 400., 151., {0, 1}, 60.);
    auto const& w = in.add(station, 2, constructed_hits::coordinate(2, 400., 151.), 60.);
    in.add_next_to(w, station, 2, constructed_hits::coordinate(2, 400., 151.) + s_pitch, 80.);
  }
  auto const expected = points_of(in);
  BOOST_TEST_REQUIRE(expected.size() >= 4u);
  std::mt19937_64 random(213);
  for (int i = 0; i < 20; ++i) {
    std::shuffle(in.hits.begin(), in.hits.end(), random);
    auto const points = points_of(in);
    BOOST_TEST_REQUIRE(points.size() == expected.size());
    for (std::size_t k = 0; k < points.size(); ++k) {
      BOOST_TEST((points[k].position == expected[k].position)); // bit for bit
      BOOST_TEST((points[k].covariance == expected[k].covariance));
      BOOST_TEST(points[k].chi2 == expected[k].chi2);
    }
  }
}

BOOST_AUTO_TEST_CASE(no_hits_no_points) { BOOST_TEST(points_of(constructed_hits()).empty()); }

FIX_TEST_EXIT
