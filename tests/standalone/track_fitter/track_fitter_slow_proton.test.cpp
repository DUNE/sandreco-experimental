#define BOOST_TEST_MODULE track_fitter_slow_proton
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include "known_planes.hpp"

#include <annealing.hpp>

#include <cmath>
#include <vector>

// A proton that loses most of its energy in the tracker, fitted from its last plane, with the material of the geometry.

using sand::test::at_plane;
using sand::test::exact_hits;
using sand::tracker::state;

namespace {

  sand::particle const s_proton{2212, "proton", 938.27209, 1., "Baryon"};

  double momentum(const state& s) { return 1. / std::abs(s.qop()); }

} // namespace

BOOST_AUTO_TEST_CASE(the_momentum_at_the_first_plane) {
  sand::test::tracker_context("map");
  auto const track    = sand::test::track(100., 3., 0.1, -0.15, 350., 1, 100.);
  auto planes         = sand::test::planes_of(exact_hits(track, {1, 2, 3, 4, 5}, s_proton));
  auto const at_last  = at_plane(track, planes.front().z, s_proton);
  auto const at_first = at_plane(track, planes.back().z, s_proton);
  BOOST_TEST_INFO("momentum: " << momentum(at_first) << " MeV, then " << momentum(at_last));
  BOOST_TEST_REQUIRE(momentum(at_last) < 0.8 * momentum(at_first));
  auto const start   = sand::test::moved_start(at_last, state::vector_t(1., -1., 0.5, -0.5, 0.5, -1.));
  auto const& kalman = sand::test::propagator();
  double const lengths =
      kalman.propagation().material.radiation_lengths(at_last.position(), at_last.direction(), planes.back().z);
  auto const decided = anneal(planes, start, s_proton, lengths, {{81., 81., 9., 4., 1., 1.}, 9., 10, 0.001}, kalman);
  BOOST_TEST_REQUIRE(decided.failure == "");
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_TEST_INFO("parameter " << i << ": " << decided.states.back().par[i] << ", true " << at_first.par[i]);
    BOOST_TEST(std::abs(sand::test::pull(decided.states.back(), at_first, i)) < 1.);
  }
  BOOST_TEST(std::abs(momentum(decided.states.back()) / momentum(at_first) - 1.) < 0.05);
}

FIX_TEST_EXIT
