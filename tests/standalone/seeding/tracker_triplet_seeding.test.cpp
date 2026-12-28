#define BOOST_TEST_MODULE tracker_triplet_seeding
#include <boost/test/included/unit_test.hpp>

#include <seeding/triplet_seeding.hpp>
#include <test_helpers.hpp>

#include <tracker/state.h>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <array>
#include <cmath>

// The triplet seeder on constructed points (triplet_seeding.hpp): the circle of three station points and the sign of
// q/p. The parts common to the seeders are in seeding_utilities.

namespace sk = sand::tracker::seeding;
namespace kf = sand::tracker::kalman;
using sand::tracker::state;

// The least sine of the angle of the field with z: the default of the key bending_frame.min_sin of seed_finder
constexpr double s_min_sin = 0.1;

namespace {

  /// A point of a station with an exact position and a variance of 1 mm^2 in x and y
  sk::station_point exact_point(std::size_t station, double x, double y, double z) {
    sk::station_point p;
    p.station = station;
    p.position = sand::pos_3d(x, y, z);
    p.cov      = sk::xy_covariance(ROOT::Math::SMatrixIdentity());
    return p;
  }

} // namespace

BOOST_AUTO_TEST_CASE(circle_and_sign_of_q_over_p) {
  // B along +x: a positive particle moving towards +z is pushed towards +y (F = q v x B); with ty = 0 at z = 0 its
  // trajectory in the bending plane is y = R - sqrt(R^2 - z^2), R = p_T / (kappa B), kappa = c_light * tesla
  double const B = 0.6, p_t = 500., kappa = CLHEP::c_light * CLHEP::tesla, R = p_t / (kappa * B);
  auto const frame = sk::make_bending_frame({B, 0., 0.}, s_min_sin);
  auto const y_of  = [R](double z) { return R - std::sqrt(R * R - z * z); };
  std::array<double, 3> const z{0., 35., 70.};
  double chi2;
  // Straight in x
  {
    auto const st = sk::triplets::detail::circle_state(exact_point(0, 100., y_of(z[0]), z[0]),
                                                       exact_point(1, 100., y_of(z[1]), z[1]),
                                                       exact_point(2, 100., y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[state::QOP] == 1. / p_t, boost::test_tools::tolerance(1e-9));
    BOOST_TEST(st->par[state::TY] == z[2] / std::sqrt(R * R - z[2] * z[2]), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(std::abs(st->par[state::TX]) < 1e-15);
    BOOST_TEST(st->par[state::Y] == y_of(z[2]), boost::test_tools::tolerance(1e-12));
    BOOST_TEST(st->par[state::X] == 100.);
    BOOST_TEST((st->motion == sand::tracker::z_direction::downstream));
    BOOST_TEST(chi2 < 1e-20);
  }
  // Negative particle: the mirror image in y
  {
    auto const st = sk::triplets::detail::circle_state(exact_point(0, 100., -y_of(z[0]), z[0]),
                                                       exact_point(1, 100., -y_of(z[1]), z[1]),
                                                       exact_point(2, 100., -y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[state::QOP] == -1. / p_t, boost::test_tools::tolerance(1e-9));
  }
  // The same points in the reversed field are those of a negative particle
  {
    auto const rev = sk::make_bending_frame({-B, 0., 0.}, s_min_sin);
    auto const st  = sk::triplets::detail::circle_state(exact_point(0, 100., y_of(z[0]), z[0]),
                                                        exact_point(1, 100., y_of(z[1]), z[1]),
                                                        exact_point(2, 100., y_of(z[2]), z[2]), rev, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[state::QOP] == -1. / p_t, boost::test_tools::tolerance(1e-9));
  }
  // Motion along B: x = 100 + lambda s, s the arc length from the first point; p = p_T sqrt(1 + lambda^2)
  {
    double const lambda = 0.3;
    auto const x_of     = [&](double zz) { return 100. + lambda * R * std::asin(zz / R); };
    auto const st = sk::triplets::detail::circle_state(exact_point(0, x_of(z[0]), y_of(z[0]), z[0]),
                                                       exact_point(1, x_of(z[1]), y_of(z[1]), z[1]),
                                                       exact_point(2, x_of(z[2]), y_of(z[2]), z[2]), frame, z[2], chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[state::QOP] == 1. / (p_t * std::sqrt(1. + lambda * lambda)), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(st->par[state::TX] == lambda * R / std::sqrt(R * R - z[2] * z[2]), boost::test_tools::tolerance(1e-9));
    BOOST_TEST(chi2 < 1e-12);
  }
  // Collinear points: no curvature
  {
    auto const st = sk::triplets::detail::circle_state(exact_point(0, 0., 0., 0.), exact_point(1, 0., 3.5, 35.),
                                                       exact_point(2, 0., 7., 70.), frame, 70., chi2);
    BOOST_TEST_REQUIRE(st.has_value());
    BOOST_TEST(st->par[state::QOP] == 0.);
    BOOST_TEST(st->par[state::TY] == 0.1, boost::test_tools::tolerance(1e-12));
  }
}

FIX_TEST_EXIT
