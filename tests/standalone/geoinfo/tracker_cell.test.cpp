#define BOOST_TEST_MODULE tracker_cell
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/cell.hpp>

#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

// The part of a line inside the cells of the tracker. The expected values are calculated by hand, in the plane
// perpendicular to the wire: y is the coordinate across the wire, z the one along z, both from the wire, in mm.

using sand::dir_3d;
using sand::pos_3d;

namespace {
  using tracker_info     = sand::geoinfo::tracker_info;
  using rectangular_cell = tracker_info::rectangular_cell;
  using circular_cell    = tracker_info::circular_cell;
  using line_part        = tracker_info::line_part;

  constexpr double rounding = 1e-10; // of a few operations on coordinates up to 1000 mm

  tracker_info::wire_ptr make_wire(const pos_3d& head, const pos_3d& tail) {
    auto wire  = std::make_unique<tracker_info::wire>();
    wire->head = head;
    wire->tail = tail;
    return wire;
  }

  /// A wire along x through the origin: across the wire is y
  tracker_info::wire_ptr wire_along_x() { return make_wire(pos_3d(-1000., 0., 0.), pos_3d(1000., 0., 0.)); }

  /// The line y = offset + slope * z: its parameter is z
  line_part part_of(const tracker_info::cell& cell, double offset, double slope) {
    return cell.part_inside(pos_3d(0., offset, 0.), dir_3d(0., slope, 1.));
  }

  void check_part(const line_part& part, double first, double last) {
    BOOST_CHECK_SMALL(part.first - first, rounding);
    BOOST_CHECK_SMALL(part.last - last, rounding);
  }
} // namespace

// The track of the issue: it enters through the upper side at z = 10/3, y = 5, and leaves through the face z = 5
BOOST_AUTO_TEST_CASE(track_that_cuts_a_corner) {
  rectangular_cell const cell(wire_along_x(), 5., 5.);
  auto const part = part_of(cell, 6., -0.3);
  check_part(part, 10. / 3., 5.);
  double const y = 6. - 0.3 * part.first;
  BOOST_CHECK_SMALL(y - 5., rounding);
  BOOST_CHECK_SMALL(std::hypot(y, part.first) - 6.01, 0.005); // 6.0093 mm, 6.01 in the issue
}

BOOST_AUTO_TEST_CASE(lines_that_cross_a_rectangle) {
  rectangular_cell const cell(wire_along_x(), 5., 5.);
  check_part(part_of(cell, 0., 0.5), -5., 5.);  // through the wire
  check_part(part_of(cell, 0., 2.), -2.5, 2.5); // through the wire, from side to side
  check_part(part_of(cell, 3., 0.), -5., 5.);   // parallel to z
  check_part(part_of(cell, 4., 0.5), -5., 2.);  // enters through the face z = -5, leaves through the side y = 5
  check_part(part_of(cell, 4., -0.5), -2., 5.); // enters through the side y = 5, leaves through the face z = 5
}

// y = 8 - 0.5 z passes outside the corner y = 5, z = 5: the nearest point is z = 5.2, y = 5.4, because the vector to
// the corner (-0.4, -0.2) is perpendicular to the line (-0.5, 1). The other corners follow by symmetry.
BOOST_AUTO_TEST_CASE(lines_that_miss_a_rectangle) {
  rectangular_cell const cell(wire_along_x(), 5., 5.);
  check_part(part_of(cell, 8., -0.5), 5.2, 5.2);
  check_part(part_of(cell, 8., 0.5), -5.2, -5.2);
  check_part(part_of(cell, -8., 0.5), 5.2, 5.2);
  check_part(part_of(cell, -8., -0.5), -5.2, -5.2);
}

// Two corners are equally near: the point can be next to either, so only the size of its parameter is fixed
BOOST_AUTO_TEST_CASE(lines_outside_a_rectangle_and_parallel_to_a_side) {
  rectangular_cell const cell(wire_along_x(), 10., 5.);
  auto const along_z = part_of(cell, 12., 0.);
  BOOST_CHECK_EQUAL(along_z.first, along_z.last);
  BOOST_CHECK_SMALL(std::abs(along_z.first) - 5., rounding);
  auto const along_y = cell.part_inside(pos_3d(0., 0., 7.), dir_3d(0., 1., 0.));
  BOOST_CHECK_EQUAL(along_y.first, along_y.last);
  BOOST_CHECK_SMALL(std::abs(along_y.first) - 10., rounding);
}

// At y = 7 the point is next to a corner, sqrt(7^2 + 5^2) mm from the wire. The slope moves it by slope * 5 mm at most.
BOOST_AUTO_TEST_CASE(no_jump_of_the_distance_with_a_tiny_slope) {
  rectangular_cell const cell(wire_along_x(), 5., 5.);
  auto const distance = [&cell](double slope) {
    auto const part = part_of(cell, 7., slope);
    BOOST_CHECK_EQUAL(part.first, part.last);
    return std::hypot(7. + slope * part.first, part.first);
  };
  double const tiny     = 1e-9;
  double const parallel = distance(0.);
  BOOST_CHECK_SMALL(parallel - std::sqrt(74.), rounding);
  BOOST_CHECK_SMALL(distance(tiny) - parallel, tiny * 5. + rounding);
  BOOST_CHECK_SMALL(distance(-tiny) - parallel, tiny * 5. + rounding);
}

// 20 mm across the wire and 10 mm along z: each line would give another part with the two exchanged
BOOST_AUTO_TEST_CASE(width_and_depth_are_not_exchanged) {
  rectangular_cell const cell(wire_along_x(), 10., 5.);
  BOOST_CHECK_EQUAL(cell.half_width(), 10.);
  BOOST_CHECK_EQUAL(cell.half_depth(), 5.);
  check_part(part_of(cell, 0., 0.), -5., 5.);
  check_part(part_of(cell, 7., 0.), -5., 5.);
  check_part(part_of(cell, 9., 1.), -5., 1.); // y = 10 at z = 1
  check_part(cell.part_inside(pos_3d(0., 0., 3.), dir_3d(0., 1., 0.)), -10., 10.);
}

// The wire has direction (0.6, 0.8, 0), so across it is (-0.8, 0.6, 0). The line starts 6 mm across from the middle of
// the wire, (250, 400, 1000) mm, with slope -0.3 across and 2 along the wire: the part is that of the issue.
BOOST_AUTO_TEST_CASE(wire_not_along_x_and_line_with_a_component_along_it) {
  rectangular_cell const cell(make_wire(pos_3d(100., 200., 1000.), pos_3d(400., 600., 1000.)), 5., 5.);
  check_part(cell.part_inside(pos_3d(245.2, 403.6, 1000.), dir_3d(1.44, 1.42, 1.)), 10. / 3., 5.);
  circular_cell const tube(make_wire(pos_3d(100., 200., 1000.), pos_3d(400., 600., 1000.)), 2.5);
  // 1.5 mm across, parallel to z across the wire: half of the chord is 2 mm
  check_part(tube.part_inside(pos_3d(248.8, 400.9, 1000.), dir_3d(1.2, 1.6, 1.)), -2., 2.);
}

// y = offset - 0.3 z leaves the cell through the corner y = 5, z = 5, at offset = 6.5. The fastest limit, the entry
// z = (offset - 5) / 0.3 before the corner, moves by step / 0.3.
BOOST_AUTO_TEST_CASE(no_jump_when_the_line_leaves_the_cell) {
  rectangular_cell const cell(wire_along_x(), 5., 5.);
  double const step = 1e-3;
  auto previous     = part_of(cell, 6.4, -0.3);
  BOOST_CHECK_LT(previous.first, previous.last);
  for (int i = 1; i <= 200; ++i) {
    auto const part = part_of(cell, 6.4 + i * step, -0.3);
    BOOST_CHECK_LE(part.first, part.last);
    BOOST_CHECK_LE(std::abs(part.first - previous.first), step / 0.3 + rounding);
    BOOST_CHECK_LE(std::abs(part.last - previous.last), step / 0.3 + rounding);
    previous = part;
  }
  BOOST_CHECK_EQUAL(previous.first, previous.last);
}

BOOST_AUTO_TEST_CASE(lines_and_a_circle) {
  circular_cell const cell(wire_along_x(), 2.5);
  BOOST_CHECK_EQUAL(cell.radius(), 2.5);
  check_part(part_of(cell, 1.5, 0.), -2., 2.); // 1.5, 2, 2.5 is a right triangle
  check_part(part_of(cell, 3., 0.), 0., 0.);
  // From y = 4, z = 0 with direction (-3, 4): the nearest point is y = 2.56, z = 1.92, 3.2 mm from the wire
  check_part(cell.part_inside(pos_3d(0., 4., 0.), dir_3d(0., -3., 4.)), 0.48, 0.48);
}

// The point of y = offset + slope * z nearest to the wire is at z = -offset * slope / (1 + slope^2)
BOOST_AUTO_TEST_CASE(nearest_point_is_inside_a_crossed_circle) {
  circular_cell const cell(wire_along_x(), 2.5);
  for (double const offset : {-2.4, -1., 0., 0.3, 2.4}) {
    for (double const slope : {-3., -0.2, 0., 1., 10.}) {
      auto const part      = part_of(cell, offset, slope);
      double const nearest = -offset * slope / (1. + slope * slope);
      BOOST_CHECK_LT(part.first, nearest);
      BOOST_CHECK_GT(part.last, nearest);
    }
  }
}

// With a direction twice as long the same points have half the parameter
BOOST_AUTO_TEST_CASE(length_of_the_direction) {
  rectangular_cell const rectangle(wire_along_x(), 5., 5.);
  circular_cell const circle(wire_along_x(), 2.5);
  check_part(rectangle.part_inside(pos_3d(0., 6., 0.), dir_3d(0., -0.6, 2.)), 5. / 3., 2.5);
  check_part(rectangle.part_inside(pos_3d(0., 8., 0.), dir_3d(0., -1., 2.)), 2.6, 2.6);
  check_part(circle.part_inside(pos_3d(0., 1.5, 0.), dir_3d(0., 0., 2.)), -1., 1.);
}

BOOST_AUTO_TEST_CASE(line_parallel_to_the_wire) {
  auto const head = pos_3d(100., 200., 1000.);
  auto const tail = pos_3d(400., 600., 1000.);
  rectangular_cell const rectangle(make_wire(head, tail), 5., 5.);
  circular_cell const circle(make_wire(head, tail), 2.5);
  for (double const length : {1., -0.3, 1. / 7.}) {
    BOOST_CHECK_THROW(rectangle.part_inside(head, length * (tail - head)), std::invalid_argument);
    BOOST_CHECK_THROW(circle.part_inside(head, length * (tail - head)), std::invalid_argument);
  }
}

BOOST_AUTO_TEST_CASE(dimensions_must_be_positive) {
  for (double const wrong : {0., -1., std::nan("")}) {
    BOOST_CHECK_THROW(rectangular_cell(wire_along_x(), wrong, 5.), std::invalid_argument);
    BOOST_CHECK_THROW(rectangular_cell(wire_along_x(), 5., wrong), std::invalid_argument);
    BOOST_CHECK_THROW(circular_cell(wire_along_x(), wrong), std::invalid_argument);
  }
}

BOOST_AUTO_TEST_CASE(the_cell_owns_its_wire) {
  auto wire         = wire_along_x();
  auto const* given = wire.get();
  circular_cell const cell(std::move(wire), 2.5);
  BOOST_CHECK_EQUAL(&cell.sense_wire(), given);
}

FIX_TEST_EXIT
