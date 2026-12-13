#define BOOST_TEST_MODULE tracker_hit
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <kalman/measurement.hpp>
#include <kalman/tracker_hit.hpp>

#include <geoinfo/tracker_info.hpp>

#include <tracker/digi.h>
#include <tracker/hit.h>

#include <random>
#include <stdexcept>

// sand::tracker::kalman::make_hit() and crossing_time(): the hit of a digit on a known wire, against a hand
// calculation. The numbers are chosen so that every quantity is exact in binary floating point (a 3-4-5 wire 2000 mm
// long, drift velocity 1/16 mm/ns, wire velocity 200 mm/ns), so the checks are exact.

namespace {

  using sand::tracker::kalman::reco_calibration;

  /// v_d = 1/16 mm/ns, v_w = 200 mm/ns, resolution 3.5 ns (not used), t0 = 12 ns
  reco_calibration const cal{0.0625, 200., 3.5, 12.};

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
  auto const h = sand::tracker::kalman::make_hit(7, d, w, cal);

  // Specific quantities
  BOOST_TEST(h.digit() == 7u);
  BOOST_TEST(h.channel().raw == w.daq_channel.raw);
  BOOST_TEST(h.tdc() == 500.);

  // Base quantities: centre = midpoint, axis = unit vector head -> tail, width = maximum radius
  BOOST_TEST(h.centre().x() == 0.);
  BOOST_TEST(h.centre().y() == 900.);
  BOOST_TEST(h.centre().z() == 3000.);
  BOOST_TEST(h.axis().x() == 0.6);
  BOOST_TEST(h.axis().y() == 0.8);
  BOOST_TEST(h.axis().z() == 0.);
  BOOST_TEST(h.width() == 5.);
  BOOST_TEST(h.max_radius() == h.width()); // the same value, stored once

  // Crossing time by hand: maximum drift time 5 / (1/16) = 80 ns, propagation along the whole wire 2000 / 200 =
  // 10 ns, offset 12 ns. earliest = 500 - (80 + 10 + 12) = 398 ns, latest = 500 - 12 = 488 ns, best = 443 ns.
  BOOST_TEST(h.t().earliest() == 398.);
  BOOST_TEST(h.t().latest() == 488.);
  BOOST_TEST(h.t().best() == 443.);
}

BOOST_AUTO_TEST_CASE(crossing_time_contains_the_true_time) {
  // TDC from the measurement model at random drift distance and position along the wire: the true crossing time is
  // inside the interval. The extremes of d and L give the ends of the interval.
  std::mt19937 rng(176);
  std::uniform_real_distribution<double> u(0., 1.);
  double const radius = 5., length = 2000.;
  for (int i = 0; i < 1000; ++i) {
    double const t   = 1000. * u(rng);
    double const tdc = t + cal.drift_time(radius * u(rng)) + length * u(rng) / cal.wire_velocity + cal.t0_offset;
    auto const range = sand::tracker::kalman::crossing_time(tdc, radius, length, cal);
    BOOST_TEST(range.contains(t));
  }
  // d = 0 and L = 0: the latest time; d = radius and L = length: the earliest. Exact with these numbers.
  BOOST_TEST(sand::tracker::kalman::crossing_time(212., radius, length, cal).latest() == 200.);
  BOOST_TEST(sand::tracker::kalman::crossing_time(302., radius, length, cal).earliest() == 200.);
}

BOOST_AUTO_TEST_CASE(zero_length_wire_is_rejected) {
  auto w = known_wire();
  w.tail = w.head;
  sand::tracker::digi const d(w.daq_channel, 500., 1.5);
  BOOST_CHECK_THROW(sand::tracker::kalman::make_hit(0, d, w, cal), std::invalid_argument);
}

FIX_TEST_EXIT
