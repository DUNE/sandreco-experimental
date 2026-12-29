#pragma once

#include "space_points.hpp"

#include <magnetic_field/magnetic_field.hpp>
#include <tracker/state.h>

#include <array>
#include <vector>

namespace sand::tracker {

  /// Three points that can be of one track, and the straight line through them.
  struct point_triplet {
    std::array<const space_point*, 3> points; ///< Upstream to downstream, not owned
    state line; ///< At the most downstream point, towards +z, with q/p = 0 and time 0; no covariance
  };

  /// What makes three points a triplet: keys of sand::tracker::seed_finder.
  struct triplet_settings {
    double time_tolerance; ///< Error allowed on the times [ns]
    int max_gap;           ///< Stations skipped at most in a triplet
    double max_slope;      ///< Largest slope across the field between two points
    double max_line_chi2;  ///< Largest chi2 of the line along the field, 1 degree of freedom
  };

  /**
   * @brief The triplets of points in different stations that can be of one track.
   *
   * Every point is tried as the most downstream one. The other two are searched upstream, each in the nearest station
   * that has a suitable point: the hits have a common time, the slope is small enough across the field, where the track
   * bends, and the three points are on a line along it, where it does not. The direction of the field is that at the
   * middle point.
   *
   * @param points The points, ordered by station (build_space_points()); the triplets refer to them
   * @throws std::invalid_argument if the field at a middle point is zero or along z: the stations do not see it bend
   */
  std::vector<point_triplet> join_points(const std::vector<space_point>& points, const magnetic_field& field,
                                         const triplet_settings& settings);

} // namespace sand::tracker
