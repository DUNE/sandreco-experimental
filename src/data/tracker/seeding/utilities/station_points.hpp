#pragma once

#include "wire_groups.hpp"

#include <common/sand.h>
#include <common/utils/settings_checks.h>

#include <Math/SMatrix.h>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

/**
 * @file station_points.hpp
 * @brief The points of a station, where the groups of adjacent wires (wire_groups.hpp) of two or three views cross,
 *        with their uncertainty, and their settings. One of the seeding utilities (seeding/utilities/). Nothing here
 * reads sand::geoinfo or the Monte Carlo truth: the seeder gives the place of each wire. Checked on constructed wires by
 * the standalone test tracker_seeding_utilities. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  // A quiet NaN, and the values of a setting that is not set (common/utils/settings_checks.h)
  using sand::utils::s_nan;
  using sand::utils::s_unset_count;
  using sand::utils::s_unset_int;

  /// Settings of the station points (keys `points.*` of sand::tracker::seeding::seed_builder); NaN until set.
  struct point_config {
    double max_chi2{s_nan};     ///< Largest chi2 (1 degree of freedom) of the three views of a point, > 0
    double min_crossing{s_nan}; ///< Least |sin| of the angle between the wires of two views that cross, in (0, 1]
  };

  /**
   * @brief Check the settings of the station points.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid;
   *         NaN (not set) and infinite values are problems
   */
  std::optional<std::string> check(const point_config& cfg);

  /// Covariance of a position in the xy plane [mm^2]: symmetric, (0, 0) for x, (1, 1) for y
  using xy_covariance = ROOT::Math::SMatrix<double, 2, 2, ROOT::Math::MatRepSym<double, 2>>;

  /// An xy_covariance with every element NaN: one not computed yet
  inline xy_covariance unset_xy_covariance() {
    xy_covariance c;
    c(0, 0) = c(0, 1) = c(1, 1) = s_nan;
    return c;
  }

  /**
   * @brief A point of a station: where the groups of two or three views cross, with its uncertainty.
   *
   * The position is the least-squares solution of n_k . (x, y) = c_k over its groups k, each with the uncertainty of
   * its coordinate, and the covariance its inverse normal matrix. With stereo views the coordinate across the wires
   * (about y for wires along x) is measured by every view, the one along them only through the stereo angle, with an
   * uncertainty larger by about 1 / sin(stereo angle).
   */
  struct station_point {
    std::size_t station{0};                     ///< Station, by position in z order
    std::vector<std::size_t> groups;            ///< Its groups, by position in the input of make_station_points()
    sand::pos_3d position{s_nan, s_nan, s_nan}; ///< Position [mm]: x and y from its groups, z their mean z
    xy_covariance cov{unset_xy_covariance()};   ///< Covariance of the x and y of the position [mm^2]
    double chi2{0.};                            ///< chi2 of the views (1 degree of freedom with three, 0 with two)

    /// Number of views of the point: 2 (flagged, no third view) or 3
    int views() const { return static_cast<int>(groups.size()); }
  };

  /**
   * @brief The points of one station from its groups.
   *
   * - Three views: every triple of groups of three distinct views is a point if its chi2 is at most max_chi2. The
   *   third view removes the ghosts, the crossings of the groups of different particles.
   * - Two views: a pair of groups of two views that cross (|sin| of the angle of their wires at least min_crossing)
   *   is a point, flagged by views() == 2, if neither group is in a point of three views: the views of a particle
   *   with a group missing in the third view (an inefficiency, the edge of a view), or a station with two views.
   *
   * The points are ordered by number of views (three first), then by their groups.
   *
   * @param groups The groups of one station (make_groups())
   * @param cfg    Settings
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws std::invalid_argument if the groups are not all of one station
   */
  std::vector<station_point> make_station_points(const std::vector<wire_group>& groups, const point_config& cfg);

} // namespace sand::tracker::seeding
