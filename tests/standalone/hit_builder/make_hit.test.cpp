#define BOOST_TEST_MODULE make_hit
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <processes/tracker/hit_builder/make_hit.hpp>

#include <kalman/measurement.hpp>

#include <geoinfo/tracker_info.hpp>

#include <tracker/digi.h>
#include <tracker/wire_hit.h>

#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <stdexcept>

// sand::tracker::make_hit(): the hit of a digit on a known wire, against a hand
// calculation. The numbers are chosen so that every quantity is exact in binary floating point (a 3-4-5 wire 2000 mm
// long, drift velocity 1/16 mm/ns, wire velocity 200 mm/ns), so the checks are exact. And the default constructed
// sand::tracker::wire_hit, which is invalid.

namespace {

  using sand::tracker::kalman::reco_calibration;

  /// v_d = 1/16 mm/ns, v_w = 200 mm/ns, resolution 3.5 ns (not used), t0 = 12 ns
  reco_calibration const cal{{0.0625}, 200., 3.5, 12.};

  /// Wire from (-600, 100, 3000) to (600, 1700, 3000) mm: direction (0.6, 0.8, 0), length 2000 mm; radius 5 mm.
  sand::geoinfo::tracker_info::wire known_wire() {
    sand::geoinfo::tracker_info::wire w{};
    w.head            = sand::pos_3d(-600., 100., 3000.);
    w.tail            = sand::pos_3d(600., 1700., 3000.);
    w.max_radius      = 5.;
    w.daq_channel     = sand::channel_id{};
    w.daq_channel.raw = 0x0102030405060708ull;
    return w;
  }

} // namespace

BOOST_AUTO_TEST_CASE(hit_of_a_known_wire) {
  auto const w = known_wire();
  sand::tracker::digi const d(w.daq_channel, 500., 1.5);
  auto const h = sand::tracker::make_hit(7, d, w, cal);

  // The quantities of the digit
  BOOST_TEST(h.digit() == 7u);
  BOOST_TEST(h.channel().raw == w.daq_channel.raw);
  BOOST_TEST(h.tdc() == 500.);

  // Crossing time by hand: maximum drift time 5 / (1/16) = 80 ns, propagation along the whole wire 2000 / 200 =
  // 10 ns, offset 12 ns. earliest = 500 - (80 + 10 + 12) = 398 ns, latest = 500 - 12 = 488 ns, best = 443 ns.
  BOOST_TEST(h.crossing_interval().earliest() == 398.);
  BOOST_TEST(h.crossing_interval().latest() == 488.);
  BOOST_TEST(h.crossing_interval().best() == 443.);
}

// The only check of the crossing interval of a hit: a digit whose interval is not finite (an infinite TDC) is an
// error; every hit made has a finite interval, on which the time windows rely
BOOST_AUTO_TEST_CASE(non_finite_interval_is_an_error) {
  auto const w     = known_wire();
  double const inf = std::numeric_limits<double>::infinity();
  for (double tdc : {inf, -inf}) {
    BOOST_TEST_CONTEXT(tdc) {
      sand::tracker::digi const d(w.daq_channel, tdc, 1.5);
      BOOST_CHECK_THROW(sand::tracker::make_hit(7, d, w, cal), std::exception);
    }
  }
  sand::tracker::digi const d(w.daq_channel, 500., 1.5);
  auto const t = sand::tracker::make_hit(7, d, w, cal).crossing_interval();
  BOOST_TEST((std::isfinite(t.earliest()) && std::isfinite(t.best()) && std::isfinite(t.latest())));
}

BOOST_AUTO_TEST_CASE(default_constructed_hit_is_invalid) {
  // The hit that ROOT constructs before reading: no digit, NaN TDC and interval
  sand::tracker::wire_hit const h;
  BOOST_TEST(h.digit() == std::numeric_limits<std::size_t>::max());
  BOOST_TEST(std::isnan(h.tdc()));
  BOOST_TEST(std::isnan(h.crossing_interval().earliest()));
  BOOST_TEST(std::isnan(h.crossing_interval().best()));
  BOOST_TEST(std::isnan(h.crossing_interval().latest()));
}

FIX_TEST_EXIT
