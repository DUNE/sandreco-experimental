#define BOOST_TEST_MODULE tracker_info_catenary
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

#include <cmath>

// What concerns sand::geoinfo::tracker_info::wire::actual(): the catenary sag correction of a measured point and
// its guard for wires whose catenary is not set. No loader fills the catenaries yet, so catenary::a is NAN by
// default and actual() must return the point unchanged instead of propagating NaN. Recreates the June 2025 fix
// from the abandoned 51-tracklet-and-tracklet-finder branch against the current geoinfo (issue 195).

using sand::geoinfo;
using sand::pos_3d;

namespace {

  /// A wire 200 mm long along the global x axis, head to tail, with no catenary set.
  geoinfo::tracker_info::wire make_wire() {
    geoinfo::tracker_info::wire w{};
    w.head = pos_3d(-100., 0., 0.);
    w.tail = pos_3d(100., 0., 0.);
    return w;
  }

} // namespace

BOOST_AUTO_TEST_SUITE(tracker_info_catenary)

// With the catenary unset, actual() skips the correction and leaves the point unchanged.
BOOST_AUTO_TEST_CASE(unset_catenary_leaves_the_point_unchanged) {
  auto w = make_wire();
  BOOST_CHECK(std::isnan(w.catenaries[0].a));
  pos_3d const measured(-30., 12.5, 7.);
  auto const corrected = w.actual(measured);
  BOOST_CHECK_EQUAL(corrected.x(), measured.x());
  BOOST_CHECK_EQUAL(corrected.y(), measured.y());
  BOOST_CHECK_EQUAL(corrected.z(), measured.z());
}

// With the catenary set, actual() applies the sag correction a*cosh((x - x_min)/a) - a to the y coordinate.
BOOST_AUTO_TEST_CASE(set_catenary_applies_the_sag_correction) {
  auto w                  = make_wire();
  w.catenaries[0].minimum = pos_3d(0., 0., 0.);
  w.catenaries[0].a       = 1000.; // mm
  pos_3d const measured(50., 12.5, 7.);
  auto const corrected = w.actual(measured);
  // the same expression as the implementation, same association
  double const expected_y = measured.y() + (1000. * std::cosh(50. / 1000.) - 1000.);
  BOOST_CHECK_CLOSE(corrected.y(), expected_y, 1e-9);
  BOOST_CHECK_EQUAL(corrected.x(), measured.x());
  BOOST_CHECK_EQUAL(corrected.z(), measured.z());
  BOOST_CHECK(corrected.y() > measured.y()); // the correction lifts the point: the wire sags
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT