/**
 * @file
 * @brief Implementation of the shapes of the cells.
 */

#include <cell.hpp>

#include <Math/VectorUtil.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace sand {

  namespace {

    double checked_dimension(double value, const char* name) {
      if (!(value > 0.)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::geoinfo::tracker_info::cell: the {} must be positive, not {} mm.", name, value));
      }
      return value;
    }

    void check_not_parallel(const geoinfo::tracker_info::wire& sense_wire, const dir_3d& direction) {
      constexpr double min_sine = 1e-12; // a smaller sine of the angle between the two is only rounding
      const double squared_sine = direction.Unit().Cross(sense_wire.direction().Unit()).Mag2();
      // Written as !(... > ...) so that a direction that is zero or NaN is rejected too
      if (!(squared_sine > min_sine * min_sine)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::geoinfo::tracker_info::cell: the line with direction {} is parallel to the wire.",
                               direction));
      }
    }

    /// The interval of t where |position + t * direction| <= half_size. It is empty, first > second, only if the
    /// direction is zero and the position is outside.
    std::pair<double, double> between_faces(double position, double direction, double half_size) {
      constexpr double infinity = std::numeric_limits<double>::infinity();
      if (direction == 0.) {
        return std::abs(position) <= half_size ? std::pair(-infinity, infinity) : std::pair(infinity, -infinity);
      }
      return std::minmax({(-half_size - position) / direction, (half_size - position) / direction});
    }

  } // namespace

  geoinfo::tracker_info::rectangular_cell::rectangular_cell(wire_ptr sense_wire, double half_width, double half_depth)
    : cell(std::move(sense_wire)),
      m_half_width(checked_dimension(half_width, "half width")),
      m_half_depth(checked_dimension(half_depth, "half depth")) {}

  std::optional<geoinfo::tracker_info::line_segment>
  geoinfo::tracker_info::rectangular_cell::part_inside(const pos_3d& position, const dir_3d& direction) const {
    check_not_parallel(sense_wire(), direction);
    const dir_3d across    = sense_wire().direction().Cross(dir_3d(0., 0., 1.)).Unit();
    const dir_3d from_wire = position - sense_wire().head;
    const auto width       = between_faces(from_wire.Dot(across), direction.Dot(across), m_half_width);
    const auto depth       = between_faces(from_wire.z(), direction.z(), m_half_depth);
    const double first     = std::max(width.first, depth.first);
    const double last      = std::min(width.second, depth.second);
    if (first > last) {
      return std::nullopt;
    }
    return line_segment{position + first * direction, position + last * direction};
  }

  geoinfo::tracker_info::circular_cell::circular_cell(wire_ptr sense_wire, double radius)
    : cell(std::move(sense_wire)), m_radius(checked_dimension(radius, "radius")) {}

  std::optional<geoinfo::tracker_info::line_segment>
  geoinfo::tracker_info::circular_cell::part_inside(const pos_3d& position, const dir_3d& direction) const {
    check_not_parallel(sense_wire(), direction);
    // Without the components along the wire the cell is a circle around the origin
    const dir_3d along            = sense_wire().direction();
    const dir_3d flat_position    = ROOT::Math::VectorUtil::PerpVector(position - sense_wire().head, along);
    const dir_3d flat_direction   = ROOT::Math::VectorUtil::PerpVector(direction, along);
    const double nearest          = -flat_position.Dot(flat_direction) / flat_direction.Mag2();
    const double squared_distance = (flat_position + nearest * flat_direction).Mag2();
    if (squared_distance > m_radius * m_radius) {
      return std::nullopt;
    }
    const double half_chord = std::sqrt((m_radius * m_radius - squared_distance) / flat_direction.Mag2());
    return line_segment{position + (nearest - half_chord) * direction, position + (nearest + half_chord) * direction};
  }

} // namespace sand
