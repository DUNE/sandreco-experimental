#pragma once

#include "time_overlap.hpp"

#include <common/sand.h>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>

#include <Math/SMatrix.h>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /// A point of a station where groups of adjacent wires of different views cross.
  struct space_point {
    using covariance_t = ROOT::Math::SMatrix<double, 2, 2, ROOT::Math::MatRepSym<double, 2>>;

    std::size_t station;     ///< Position of its station along z
    pos_3d position;         ///< x and y from the crossing, z the mean of the groups [mm]
    covariance_t covariance; ///< Of x and y [mm^2]
    double chi2;             ///< Of the crossing: 1 degree of freedom with three views, 0 with two
    time_overlap time;       ///< Of all the hits of its groups
    std::vector<const kalman::located_hit*> first_hits; ///< The earliest hit of each group, by view; not owned
  };

  /**
   * @brief The points of all the stations, ordered by station.
   *
   * In each view, the hits on adjacent wires whose times overlap make a group. Three groups of the three views whose
   * times overlap make a point if they cross within max_chi2; the groups in no such point are then tried in pairs. The
   * result does not depend on the order of the hits.
   *
   * @param hits           The hits of a slice; the points refer to them
   * @param time_tolerance Error allowed on the times [ns]
   * @param max_chi2       Largest chi2 of the crossing of three views
   */
  std::vector<space_point> build_space_points(const std::vector<kalman::located_hit>& hits, double time_tolerance,
                                              double max_chi2);

} // namespace sand::tracker
