#define BOOST_TEST_MODULE track_fitter_filter_and_smooth
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include "known_planes.hpp"

#include <filter_and_smooth.hpp>

#include <cmath>
#include <random>
#include <string>
#include <vector>

// One fit with fixed weights (filter_and_smooth.hpp), on the wires of the test geometry crossed by a known pion.

using sand::test::at_plane;
using sand::test::exact_hits;
using sand::test::pion;
using sand::test::planes_of;
using sand::test::wide_start;
using sand::tracker::filter_and_smooth;
using sand::tracker::fit_plane;
using sand::tracker::smoothed_track;
using sand::tracker::state;
using sand::tracker::wire_side;

namespace {

  const state s_track = sand::test::track(100., 3., 0.1, -0.15, 1000., -1, 100.);

  std::vector<fit_plane> planes_on_true_sides(const state& track) {
    auto planes = planes_of(exact_hits(track, sand::test::long_track));
    for (auto& plane : planes) {
      bool const left                 = sand::test::true_side(plane, track) == wire_side::left;
      plane.hits.front().weight_left  = left ? 1. : 0.;
      plane.hits.front().weight_right = left ? 0. : 1.;
    }
    return planes;
  }

  smoothed_track fit(const std::vector<fit_plane>& planes, const state& start,
                     const smoothed_track* reference = nullptr) {
    return filter_and_smooth(planes, start, pion, 0., 1., reference, sand::test::propagator());
  }

} // namespace

BOOST_AUTO_TEST_CASE(exact_signals_give_the_true_state_on_every_plane) {
  auto const planes = planes_on_true_sides(s_track);
  auto start        = wide_start(at_plane(s_track, planes.front().z));
  start.par += state::vector_t(1., -1., 0.01, 0.01, 0.05 * start.qop(), 2.);
  auto const first = fit(planes, start);
  BOOST_TEST_REQUIRE(first.failure == "");
  auto const second = fit(planes, start, &first);
  BOOST_TEST_REQUIRE(second.failure == "");
  BOOST_TEST_REQUIRE(second.states.size() == planes.size());
  for (std::size_t k = 0; k < planes.size(); ++k) {
    BOOST_TEST(second.states[k].z == planes[k].z);
    auto const truth = at_plane(s_track, planes[k].z);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_TEST_INFO("plane " << k << ", parameter " << i);
      BOOST_TEST(std::abs(sand::test::pull(second.states[k], truth, i)) < 0.01);
    }
  }
}

BOOST_AUTO_TEST_CASE(the_errors_are_those_of_the_signals) {
  constexpr int s_tracks = 300;
  std::mt19937_64 engine(215);
  std::normal_distribution<double> gauss(0., 1.);
  auto const exact = planes_on_true_sides(s_track);
  auto const truth = at_plane(s_track, exact.back().z);
  auto const start = wide_start(at_plane(s_track, exact.front().z));
  state::vector_t sum, sum_of_squares;
  double chi2 = 0.;
  for (int n = 0; n < s_tracks; ++n) {
    auto planes = exact;
    for (auto& plane : planes) {
      plane.hits.front().tdc += std::sqrt(plane.hits.front().variance) * gauss(engine);
    }
    auto const fitted = fit(planes, start);
    BOOST_TEST_REQUIRE(fitted.failure == "");
    chi2 += fitted.chi2;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      double const pull = sand::test::pull(fitted.states.back(), truth, i);
      sum[i] += pull;
      sum_of_squares[i] += pull * pull;
    }
  }
  // Five standard errors, of a mean and of a mean square of s_tracks Gaussian numbers
  double const of_mean   = 5. / std::sqrt(s_tracks);
  double const of_square = 5. * std::sqrt(2. / s_tracks);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_TEST_INFO("parameter " << i << ": mean " << sum[i] / s_tracks << ", mean square "
                                 << sum_of_squares[i] / s_tracks);
    BOOST_TEST(std::abs(sum[i] / s_tracks) < of_mean);
    BOOST_TEST(std::abs(sum_of_squares[i] / s_tracks - 1.) < of_square);
  }
  double const ndf = static_cast<double>(exact.size() - state::s_dim);
  BOOST_TEST_INFO("mean chi2 " << chi2 / s_tracks << ", ndf " << ndf);
  BOOST_TEST(std::abs(chi2 / s_tracks - ndf) < 5. * std::sqrt(2. * ndf / s_tracks));
}

BOOST_AUTO_TEST_CASE(a_smaller_weight_is_a_larger_variance) {
  auto const planes = planes_on_true_sides(s_track);
  auto halved       = planes;
  for (auto& plane : halved) {
    plane.hits.front().weight_left *= 0.5;
    plane.hits.front().weight_right *= 0.5;
  }
  auto const start  = wide_start(at_plane(s_track, planes.front().z));
  auto const scaled = filter_and_smooth(planes, start, pion, 0., 2., nullptr, sand::test::propagator());
  BOOST_TEST_REQUIRE(scaled.failure == "");
  BOOST_TEST((fit(halved, start).states.back().cov == scaled.states.back().cov));
}

BOOST_AUTO_TEST_CASE(a_failed_propagation_gives_no_states) {
  auto const planes     = planes_on_true_sides(s_track);
  auto start            = wide_start(at_plane(s_track, planes.front().z));
  start.par[state::QOP] = 1. / 10.; // 10 MeV: it turns back within a few cm
  auto const failed     = fit(planes, start);
  BOOST_TEST(failed.states.empty());
  BOOST_TEST_INFO(failed.failure);
  BOOST_TEST(failed.failure.find("propagation to z = ") == 0);
}

BOOST_AUTO_TEST_CASE(hits_without_weight_give_no_states) {
  auto const hits   = exact_hits(s_track, sand::test::long_track);
  auto const planes = planes_of(hits);
  auto const failed = fit(planes, wide_start(at_plane(s_track, planes.front().z)));
  BOOST_TEST(failed.states.empty());
  BOOST_TEST(failed.failure == "no hit with a weight");
}

FIX_TEST_EXIT
