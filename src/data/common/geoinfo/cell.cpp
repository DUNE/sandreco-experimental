/**
 * @file
 * @brief Implementation of the shapes of the cells. Both work in the plane perpendicular to the wire, with the wire in
 *        the origin.
 */

#include <cell.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace sand {

  namespace {

    using line_part = geoinfo::tracker_info::line_part;
    using wire      = geoinfo::tracker_info::wire;

    /// A line with a smaller sine of the angle to the wire is parallel to it: this is rounding, not an alignment.
    constexpr double parallel_sine = 1e-12;

    /// A point or a direction in the plane perpendicular to the wire.
    struct plane_vector {
      double across; ///< Perpendicular to the wire and to z [mm]
      double z;      ///< Along z [mm]
    };

    struct plane_line {
      plane_vector position;
      plane_vector direction;
    };

    double dot(const plane_vector& a, const plane_vector& b) { return a.across * b.across + a.z * b.z; }

    plane_vector point_at(const plane_line& line, double parameter) {
      return {line.position.across + parameter * line.direction.across, line.position.z + parameter * line.direction.z};
    }

    double checked_dimension(double value, const char* name) {
      if (!(value > 0.)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::geoinfo::tracker_info::cell: the {} must be positive, not {} mm.", name, value));
      }
      return value;
    }

    /// The line as seen along the wire. A line parallel to the wire would be a point: it is an error.
    plane_line seen_along(const wire& sense_wire, const pos_3d& position, const dir_3d& direction) {
      const dir_3d along     = sense_wire.direction();
      const double length    = along.Rho(); // the wire is perpendicular to z
      const double across_x  = -along.y() / length;
      const double across_y  = along.x() / length;
      const dir_3d from_wire = position - sense_wire.head;
      const plane_line line{{across_x * from_wire.x() + across_y * from_wire.y(), from_wire.z()},
                            {across_x * direction.x() + across_y * direction.y(), direction.z()}};
      // Written as !(... > ...) so that a direction that is zero or NaN is rejected too
      if (!(std::hypot(line.direction.across, line.direction.z) > parallel_sine * std::sqrt(direction.Mag2()))) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::geoinfo::tracker_info::cell: the line with direction ({}, {}, {}) is parallel to "
                               "the wire.",
                               direction.x(), direction.y(), direction.z()));
      }
      return line;
    }

    /// The part of a line between two opposite faces, from one coordinate. Empty (first > last) if the line is outside
    /// and parallel to them.
    line_part between_faces(double position, double direction, double half_size) {
      constexpr double infinity = std::numeric_limits<double>::infinity();
      if (direction == 0.) {
        return std::abs(position) <= half_size ? line_part{-infinity, infinity} : line_part{infinity, -infinity};
      }
      const double one   = (-half_size - position) / direction;
      const double other = (half_size - position) / direction;
      return {std::min(one, other), std::max(one, other)};
    }

    /// The parameter of the point of the line nearest to a point.
    double nearest_parameter(const plane_line& line, const plane_vector& point) {
      const plane_vector to_point{point.across - line.position.across, point.z - line.position.z};
      return dot(to_point, line.direction) / dot(line.direction, line.direction);
    }

    /// The parameter of the point of the line nearest to a rectangle that the line does not cross: it is the nearest
    /// point to one of the corners.
    double nearest_to_corners(const plane_line& line, double half_width, double half_depth) {
      double nearest          = 0.;
      double nearest_distance = std::numeric_limits<double>::infinity();
      for (const plane_vector& corner : {plane_vector{-half_width, -half_depth}, plane_vector{-half_width, half_depth},
                                         plane_vector{half_width, -half_depth}, plane_vector{half_width, half_depth}}) {
        const double parameter   = nearest_parameter(line, corner);
        const plane_vector point = point_at(line, parameter);
        const double distance    = std::hypot(point.across - corner.across, point.z - corner.z);
        if (distance < nearest_distance) {
          nearest          = parameter;
          nearest_distance = distance;
        }
      }
      return nearest;
    }

  } // namespace

  geoinfo::tracker_info::rectangular_cell::rectangular_cell(wire_ptr sense_wire, double half_width, double half_depth)
    : cell(std::move(sense_wire)),
      m_half_width(checked_dimension(half_width, "half width")),
      m_half_depth(checked_dimension(half_depth, "half depth")) {}

  geoinfo::tracker_info::line_part geoinfo::tracker_info::rectangular_cell::part_inside(const pos_3d& position,
                                                                                        const dir_3d& direction) const {
    const plane_line line        = seen_along(sense_wire(), position, direction);
    const line_part inside_width = between_faces(line.position.across, line.direction.across, m_half_width);
    const line_part inside_depth = between_faces(line.position.z, line.direction.z, m_half_depth);
    const line_part inside{std::max(inside_width.first, inside_depth.first),
                           std::min(inside_width.last, inside_depth.last)};
    if (inside.first <= inside.last) {
      return inside;
    }
    // All the points alongside a parallel side are at the same distance from the cell
    if (line.direction.across == 0.) {
      return inside_depth;
    }
    if (line.direction.z == 0.) {
      return inside_width;
    }
    const double nearest = nearest_to_corners(line, m_half_width, m_half_depth);
    return {nearest, nearest};
  }

  geoinfo::tracker_info::circular_cell::circular_cell(wire_ptr sense_wire, double radius)
    : cell(std::move(sense_wire)), m_radius(checked_dimension(radius, "radius")) {}

  geoinfo::tracker_info::line_part geoinfo::tracker_info::circular_cell::part_inside(const pos_3d& position,
                                                                                     const dir_3d& direction) const {
    const plane_line line         = seen_along(sense_wire(), position, direction);
    const double nearest          = nearest_parameter(line, {0., 0.});
    const plane_vector point      = point_at(line, nearest);
    const double squared_distance = dot(point, point);
    if (squared_distance >= m_radius * m_radius) {
      return {nearest, nearest};
    }
    const double half_chord = std::sqrt((m_radius * m_radius - squared_distance) / dot(line.direction, line.direction));
    return {nearest - half_chord, nearest + half_chord};
  }

} // namespace sand
