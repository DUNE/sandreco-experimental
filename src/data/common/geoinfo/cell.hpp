#pragma once

#include <geoinfo/tracker_info.hpp>

/**
 * @file cell.hpp
 * @brief The shapes of the cells of the tracker, see sand::geoinfo::tracker_info::cell.
 */

namespace sand {

  /// The cell of a drift chamber: a rectangle around the wire, with two faces across the wire and two along z.
  class geoinfo::tracker_info::rectangular_cell : public cell {
   public:
    /**
     * @param sense_wire The wire, in the centre of the cell
     * @param half_width Half of the size across the wire, perpendicular to the wire and to z [mm]
     * @param half_depth Half of the size along z [mm]
     * @throws std::invalid_argument if a dimension is not positive
     */
    rectangular_cell(wire_ptr sense_wire, double half_width, double half_depth);

    double half_width() const { return m_half_width; } ///< Half of the size across the wire [mm]
    double half_depth() const { return m_half_depth; } ///< Half of the size along z [mm]

    /// @copydoc cell::part_inside()
    std::optional<line_segment> part_inside(const pos_3d& position, const dir_3d& direction) const override;

   private:
    double m_half_width;
    double m_half_depth;
  };

  /// The cell of a straw tube: a circle around the wire.
  class geoinfo::tracker_info::circular_cell : public cell {
   public:
    /**
     * @param sense_wire The wire, in the centre of the cell
     * @param radius     Radius of the cell [mm]
     * @throws std::invalid_argument if the radius is not positive
     */
    circular_cell(wire_ptr sense_wire, double radius);

    double radius() const { return m_radius; } ///< Radius of the cell [mm]

    /// @copydoc cell::part_inside()
    std::optional<line_segment> part_inside(const pos_3d& position, const dir_3d& direction) const override;

   private:
    double m_radius;
  };

} // namespace sand
