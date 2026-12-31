#define BOOST_TEST_MODULE tracker_track
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <tracker/track.h>
#include <tracker/wire_hit.h>

#include <cmath>
#include <cstddef>
#include <limits>

// The content of sand::tracker::track before a fit fills it, the values that are part of the file format, and the
// default constructed sand::tracker::wire_hit.

using sand::tracker::state;
using sand::tracker::wire_side;

BOOST_AUTO_TEST_CASE(default_fit_has_no_result) {
  sand::tracker::track_fit const fit;
  BOOST_TEST(fit.particle == 0); // not a particle: set by whoever makes the fit
  BOOST_TEST(fit.states.empty());
  BOOST_TEST(std::isnan(fit.chi2));
  BOOST_TEST(std::isnan(fit.ndf));
  BOOST_TEST(fit.failure.empty());
  sand::tracker::track_hit const hit;
  BOOST_TEST(hit.hit.get() == std::numeric_limits<std::size_t>::max()); // unset key
  BOOST_TEST(hit.weight == 0.);
}

// The order of the parameters and the values of the sides are written to file: they change only with a new format
BOOST_AUTO_TEST_CASE(values_of_the_file_format) {
  BOOST_TEST(state::X == 0u);
  BOOST_TEST(state::Y == 1u);
  BOOST_TEST(state::TX == 2u);
  BOOST_TEST(state::TY == 3u);
  BOOST_TEST(state::QOP == 4u);
  BOOST_TEST(state::T == 5u);
  BOOST_TEST(state::s_dim == 6u);
  BOOST_TEST(static_cast<int>(wire_side::left) == +1);
  BOOST_TEST(static_cast<int>(wire_side::right) == -1);
}

// The hit that ROOT constructs before reading: no digit, NaN TDC and interval
BOOST_AUTO_TEST_CASE(default_constructed_hit_is_invalid) {
  sand::tracker::wire_hit const h;
  BOOST_TEST(h.digit() == std::numeric_limits<std::size_t>::max());
  BOOST_TEST(std::isnan(h.tdc()));
  BOOST_TEST(std::isnan(h.crossing_interval().earliest()));
  BOOST_TEST(std::isnan(h.crossing_interval().best()));
  BOOST_TEST(std::isnan(h.crossing_interval().latest()));
}

FIX_TEST_EXIT
