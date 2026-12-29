#define BOOST_TEST_MODULE seed_finder_time_fit
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include "known_track.hpp"

#include <time_fit.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <vector>

// The time of a track (time_fit.hpp), on the wires of the test geometry crossed by a known track, with exact TDCs.

using sand::test::at_plane;
using sand::test::exact_hits;
using sand::test::pion;
using sand::test::track;
using sand::tracker::fit_time;
using sand::tracker::state;
using sand::tracker::time_fit_settings;
using sand::tracker::time_limits;
using sand::tracker::kalman::located_hit;

namespace {

  const std::vector<std::size_t> s_stations{1, 2, 3};
  constexpr double s_time = 100.; // [ns]
  /// The prior on q/p has no weight: the solution is the true state
  const time_fit_settings s_no_prior{1e6, 0., 20.};
  /// Far above the rounding of the solution, far below any resolution: x, y, tx, ty, q/p, t
  const std::array<double, state::s_dim> s_rounding{1e-3, 1e-3, 1e-6, 1e-6, 1e-7, 1e-3};

  const time_limits s_all_times{-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};

  std::vector<const located_hit*> pointers(const std::vector<located_hit>& hits) {
    std::vector<const located_hit*> list;
    for (auto const& hit : hits) {
      list.push_back(&hit);
    }
    return list;
  }

  std::optional<sand::tracker::time_fit> fit(const state& start, const std::vector<located_hit>& hits,
                                             const time_fit_settings& settings,
                                             const time_limits& limits = s_all_times) {
    return fit_time(start, pointers(hits), pion, sand::test::propagator(), limits, settings);
  }

  void check_same_state(const state& a, const state& b) {
    BOOST_TEST(a.z == b.z);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_TEST_INFO("parameter " << i << ": " << a.par[i] << ", " << b.par[i]);
      BOOST_TEST(std::abs(a.par[i] - b.par[i]) < s_rounding[i]);
    }
  }

} // namespace

BOOST_AUTO_TEST_CASE(the_true_state_is_the_solution) {
  auto const hits     = exact_hits(track(100., 3., 0.1, -0.15, 1000., -1, s_time), s_stations);
  auto const truth    = at_plane(track(100., 3., 0.1, -0.15, 1000., -1, s_time), hits.back().wire->z());
  auto start          = truth;
  start.par[state::T] = 0.; // the time of the start is not used
  auto const found    = fit(start, hits, s_no_prior);
  BOOST_TEST_REQUIRE(found.has_value());
  check_same_state(found->state, truth);
  BOOST_TEST(found->chi2 < 1e-6);
  BOOST_TEST(found->ndf == 3);
}

BOOST_AUTO_TEST_CASE(a_start_off_by_the_errors_of_the_points) {
  auto const known = track(100., 3., 0.1, -0.15, 1000., -1, s_time);
  auto const hits  = exact_hits(known, s_stations);
  auto const truth = at_plane(known, hits.back().wire->z());
  auto start       = truth;
  start.par += state::vector_t(20., 3., 0.03, -0.02, 0., 0.);
  start.par[state::QOP] = 0.;
  auto const found      = fit(start, hits, {0.01, 0., 20.});
  BOOST_TEST_REQUIRE(found.has_value());
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    double const error = std::sqrt(found->state.cov(i, i));
    BOOST_TEST_INFO("parameter " << i << ": " << found->state.par[i] << " +- " << error << ", true " << truth.par[i]);
    BOOST_TEST(std::abs(found->state.par[i] - truth.par[i]) < error);
  }
}

BOOST_AUTO_TEST_CASE(the_time_of_a_late_spill) {
  // 1e10 ns: the TDCs are exact to 2e-6 ns only
  constexpr double late = 1e10;
  auto const early_hits = exact_hits(track(100., 3., 0.1, -0.15, 1000., -1, s_time), s_stations);
  auto const late_hits  = exact_hits(track(100., 3., 0.1, -0.15, 1000., -1, s_time + late), s_stations);
  auto const start      = at_plane(track(100., 3., 0.1, -0.15, 1000., -1, 0.), early_hits.back().wire->z());
  auto const early      = fit(start, early_hits, s_no_prior);
  auto const later      = fit(start, late_hits, s_no_prior);
  BOOST_TEST_REQUIRE(early.has_value());
  BOOST_TEST_REQUIRE(later.has_value());
  auto moved = later->state;
  moved.par[state::T] -= late;
  check_same_state(moved, early->state);
}

BOOST_AUTO_TEST_CASE(an_ambiguous_solution_widens_the_errors) {
  // A track along z crosses the wires at the same distances in every station: other times are almost as good
  auto const known = track(-400., 3., 0., 0., 1000., -1, s_time);
  auto const hits  = exact_hits(known, s_stations);
  auto const start = at_plane(known, hits.back().wire->z());
  auto const alone = fit(start, hits, {0.01, 0., 20.});
  auto const both  = fit(start, hits, {0.01, 4., 20.});
  BOOST_TEST_REQUIRE(alone.has_value());
  BOOST_TEST_REQUIRE(both.has_value());
  BOOST_TEST((alone->state.par == both->state.par)); // only the covariance changes
  auto const added = both->state.cov - alone->state.cov;
  BOOST_TEST(added(state::T, state::T) > 1.);
  // It is D D^T: every element is the product of two components of D
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_TEST(added(i, i) >= 0.);
    BOOST_TEST_INFO("parameter " << i);
    BOOST_TEST(std::abs(added(i, state::T) * added(i, state::T) - added(i, i) * added(state::T, state::T))
               <= 1e-6 * both->state.cov(i, i) * both->state.cov(state::T, state::T));
  }
}

BOOST_AUTO_TEST_CASE(an_ambiguous_solution_outside_the_limits_is_ignored) {
  auto const known = track(-400., 3., 0., 0., 1000., -1, s_time);
  auto const hits  = exact_hits(known, s_stations);
  auto const start = at_plane(known, hits.back().wire->z());
  time_fit_settings const ambiguous{0.01, 4., 20.};
  auto const alone     = fit(start, hits, {0.01, 0., 20.});
  auto const all_times = fit(start, hits, ambiguous);
  BOOST_TEST_REQUIRE(alone.has_value());
  BOOST_TEST_REQUIRE(all_times.has_value());
  double const best = alone->state.t();
  // The difference in time of the solution that widens the errors, without limits
  double const largest = std::sqrt(all_times->state.cov(state::T, state::T) - alone->state.cov(state::T, state::T));
  auto const within    = [&](double distance) {
    return fit(start, hits, ambiguous, {best - distance, best + distance}).value().state;
  };
  BOOST_TEST((within(1.01 * largest).cov == all_times->state.cov));
  BOOST_TEST(within(0.99 * largest).cov(state::T, state::T) < all_times->state.cov(state::T, state::T));
  BOOST_TEST((within(0.01).cov == alone->state.cov));
  BOOST_TEST((within(0.01).par == alone->state.par)); // the limits do not change the solution
}

BOOST_AUTO_TEST_CASE(too_few_hits) {
  auto const known = track(100., 3., 0.1, -0.15, 1000., -1, s_time);
  auto hits        = exact_hits(known, s_stations);
  auto const start = at_plane(known, hits.back().wire->z());
  hits.resize(7);
  auto const seven = fit(start, hits, s_no_prior);
  BOOST_TEST_REQUIRE(seven.has_value());
  BOOST_TEST(seven->ndf == 1);
  hits.resize(6);
  BOOST_TEST(!fit(start, hits, s_no_prior).has_value());
}

BOOST_AUTO_TEST_CASE(least_momentum) {
  auto const known = track(100., 3., 0.1, -0.15, 1000., -1, s_time);
  auto const hits  = exact_hits(known, s_stations);
  auto const start = at_plane(known, hits.back().wire->z());
  BOOST_TEST(fit(start, hits, {1e6, 0., 999.}).has_value());
  BOOST_TEST(!fit(start, hits, {1e6, 0., 1001.}).has_value());
}

FIX_TEST_EXIT
