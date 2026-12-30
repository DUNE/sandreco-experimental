#define BOOST_TEST_MODULE seed_finder_point_triplets
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <point_triplets.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <cmath>
#include <stdexcept>
#include <vector>

// The triplets of points and their lines (point_triplets.hpp), on constructed points.

using sand::tracker::join_points;
using sand::tracker::point_triplet;
using sand::tracker::space_point;
using sand::tracker::state;
using sand::tracker::time_overlap;
using sand::tracker::triplet_settings;

namespace {

  constexpr double s_station_distance = 35.; // [mm]
  constexpr double s_sigma_x          = 50.; // along the field, from the stereo views [mm]
  constexpr double s_sigma_y          = 4.;  // [mm]
  constexpr double s_rounding         = 1e-9;
  const triplet_settings s_settings{10., 1, 2., 9.};
  const sand::uniform_field s_field(sand::dir_3d(0.6, 0., 0.));

  space_point point(std::size_t station, double x, double y, double latest = 200.) {
    space_point p{};
    p.station          = station;
    p.position         = {x, y, s_station_distance * station};
    p.covariance(0, 0) = s_sigma_x * s_sigma_x;
    p.covariance(1, 1) = s_sigma_y * s_sigma_y;
    p.time             = time_overlap(sand::reco::timerange(latest - 100., latest - 200., latest));
    return p;
  }

  std::vector<std::size_t> stations_of(const point_triplet& t) {
    return {t.points[0]->station, t.points[1]->station, t.points[2]->station};
  }

  using stations = std::vector<std::size_t>;

} // namespace

BOOST_AUTO_TEST_CASE(points_on_a_line) {
  // x = 10 + 0.2 z, y = -5 - 0.5 z
  std::vector<space_point> points;
  for (std::size_t station : {0, 1, 2}) {
    double const z = s_station_distance * station;
    points.push_back(point(station, 10. + 0.2 * z, -5. - 0.5 * z));
  }
  auto const triplets = join_points(points, s_field, s_settings);
  BOOST_TEST_REQUIRE(triplets.size() == 1u);
  BOOST_TEST(stations_of(triplets[0]) == (stations{0, 1, 2}), boost::test_tools::per_element());
  auto const& line = triplets[0].line;
  BOOST_TEST(line.z == 70.);
  BOOST_TEST(std::abs(line.x() - 24.) < s_rounding);
  BOOST_TEST(std::abs(line.y() + 40.) < s_rounding);
  BOOST_TEST(std::abs(line.tx() - 0.2) < s_rounding);
  BOOST_TEST(std::abs(line.ty() + 0.5) < s_rounding);
  BOOST_TEST(line.qop() == 0.);
  BOOST_TEST(line.t() == 0.);
  BOOST_TEST((line.motion == sand::tracker::z_direction::downstream));
}

BOOST_AUTO_TEST_CASE(the_line_must_be_straight_only_along_the_field) {
  // The middle point is off by d: the residuals are d/3, -2d/3, d/3 and the chi2 is 2 d^2 / (3 sigma^2)
  double const limit = s_sigma_x * std::sqrt(1.5 * s_settings.max_line_chi2);
  auto const with    = [](double dx, double dy) {
    return std::vector<space_point>{point(0, 0., 0.), point(1, dx, dy), point(2, 0., 0.)};
  };
  BOOST_TEST(join_points(with(0.99 * limit, 0.), s_field, s_settings).size() == 1u);
  BOOST_TEST(join_points(with(1.01 * limit, 0.), s_field, s_settings).empty());
  BOOST_TEST(join_points(with(0., 60.), s_field, s_settings).size() == 1u); // 15 sigma, but the track bends in y
  // With the field along y, y is the coordinate that does not bend
  sand::uniform_field const along_y(sand::dir_3d(0., -0.6, 0.));
  BOOST_TEST(join_points(with(0., 60.), along_y, s_settings).empty());
}

BOOST_AUTO_TEST_CASE(the_direction_of_the_field_does_not_change_a_straight_line) {
  std::vector<space_point> const points{point(0, 10., -5.), point(1, 17., 5.), point(2, 24., 15.)};
  sand::uniform_field const oblique(sand::dir_3d(0.3, 0.4, 0.1));
  auto const triplets = join_points(points, oblique, s_settings);
  BOOST_TEST_REQUIRE(triplets.size() == 1u);
  BOOST_TEST(std::abs(triplets[0].line.x() - 24.) < s_rounding);
  BOOST_TEST(std::abs(triplets[0].line.y() - 15.) < s_rounding);
  BOOST_TEST(std::abs(triplets[0].line.tx() - 7. / s_station_distance) < s_rounding);
  BOOST_TEST(std::abs(triplets[0].line.ty() - 10. / s_station_distance) < s_rounding);
}

BOOST_AUTO_TEST_CASE(largest_slope) {
  auto const with = [](double slope) {
    double const step = slope * s_station_distance;
    return std::vector<space_point>{point(0, 0., 0.), point(1, 0., step), point(2, 0., 2. * step)};
  };
  BOOST_TEST(join_points(with(1.99), s_field, s_settings).size() == 1u);
  BOOST_TEST(join_points(with(-2.01), s_field, s_settings).empty());
}

BOOST_AUTO_TEST_CASE(points_without_a_common_time) {
  // The interval of a point is 200 ns long and the tolerance 10 ns
  std::vector<space_point> const apart{point(0, 0., 0., 200.), point(1, 0., 0., 200.), point(2, 0., 0., 411.)};
  BOOST_TEST(join_points(apart, s_field, s_settings).empty());
  std::vector<space_point> const close{point(0, 0., 0., 200.), point(1, 0., 0., 200.), point(2, 0., 0., 409.)};
  BOOST_TEST(join_points(close, s_field, s_settings).size() == 1u);
}

BOOST_AUTO_TEST_CASE(one_station_can_be_skipped) {
  auto const triplets_of = [](const stations& with_a_point) {
    std::vector<space_point> points;
    for (auto station : with_a_point) {
      points.push_back(point(station, 0., 0.));
    }
    std::vector<stations> found;
    for (auto const& t : join_points(points, s_field, s_settings)) {
      found.push_back(stations_of(t));
    }
    return found;
  };
  BOOST_TEST((triplets_of({0, 1, 3}) == std::vector<stations>{{0, 1, 3}}));
  BOOST_TEST((triplets_of({0, 2, 3}) == std::vector<stations>{{0, 2, 3}}));
  BOOST_TEST(triplets_of({0, 2, 4}).empty()); // two in all
  BOOST_TEST(triplets_of({0, 1, 4}).empty()); // two at once
  // The nearest station is enough
  BOOST_TEST((triplets_of({0, 1, 2, 3}) == std::vector<stations>{{0, 1, 2}, {1, 2, 3}}));
}

BOOST_AUTO_TEST_CASE(a_station_without_a_suitable_point_is_skipped) {
  std::vector<space_point> const points{point(0, 0., 0.), point(1, 0., 0.), point(2, 0., 500.), point(3, 0., 0.)};
  auto const triplets = join_points(points, s_field, s_settings);
  BOOST_TEST_REQUIRE(triplets.size() == 1u);
  BOOST_TEST(stations_of(triplets[0]) == (stations{0, 1, 3}), boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(a_point_can_be_in_many_triplets) {
  std::vector<space_point> const points{point(0, 0., 0.), point(0, 0., 20.), point(1, 0., 0.), point(2, 0., 0.),
                                        point(2, 0., 20.)};
  BOOST_TEST(join_points(points, s_field, s_settings).size() == 4u);
}

BOOST_AUTO_TEST_CASE(a_field_along_z_is_an_error) {
  std::vector<space_point> const points{point(0, 0., 0.), point(1, 0., 0.), point(2, 0., 0.)};
  sand::uniform_field const along_z(sand::dir_3d(0., 0., 0.6));
  BOOST_CHECK_THROW(join_points(points, along_z, s_settings), std::invalid_argument);
}

FIX_TEST_EXIT
