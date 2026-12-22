#pragma once

#include <common/sand.h>

/**
 * @file bending_frame.hpp
 * @brief The bending frame of the field: the axes of the plane orthogonal to B in which the seeders measure the
 *        curvature. One of the seeding utilities (seeding/utilities/). Nothing here
 * reads sand::geoinfo or the Monte Carlo truth: the seeder gives the place of each wire. Checked on constructed wires by
 * the standalone test tracker_seeding_utilities. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  /**
   * @brief The axes of the bending plane, from the field: the plane orthogonal to B.
   *
   * - b: unit vector along B, the axis of the non-bending coordinate;
   * - w: the unit vector of the plane orthogonal to B closest to +z, (z - (z . b) b) normalised, along which the
   *   particles move;
   * - v = b x w, the coordinate of the bending plane across the motion.
   *
   * In the uniform field of SAND, along x, b = x, w = z and v = -y.
   */
  struct bending_frame {
    sand::dir_3d b; ///< Along the field, unit
    sand::dir_3d w; ///< In the bending plane, closest to +z, unit
    sand::dir_3d v; ///< In the bending plane, b x w
    double field;   ///< |B| [T]
  };

  /**
   * @brief The bending frame of a field value.
   * @param field   Field [T]
   * @param min_sin Least sine of the angle between B and z: a field along z bends in the xy plane, and three points at
   *                different z do not measure that curvature
   * @throws std::invalid_argument if the field is zero or its angle with z has a sine below min_sin
   */
  bending_frame make_bending_frame(const sand::dir_3d& field, double min_sin);

} // namespace sand::tracker::seeding
