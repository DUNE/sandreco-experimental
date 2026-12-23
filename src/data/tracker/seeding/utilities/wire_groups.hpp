#pragma once

#include <kalman_engine/kalman_bridge/kalman_wire.hpp>

#include <common/utils/settings_checks.h>

#include <cstddef>
#include <functional>
#include <vector>

/**
 * @file wire_groups.hpp
 * @brief The groups of adjacent wires of the hits of a seeder: the wires a particle lights crossing a view of a
 *        station. One of the parts of the seed building that do not depend on how the seeds are found (the seeding
 *        utilities, seeding/utilities/). Nothing here
 * reads sand::geoinfo or the Monte Carlo truth: the seeder gives the place of each wire. Checked on constructed wires by
 * the standalone test tracker_seeding_utilities. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  // A quiet NaN, and the values of a setting that is not set (common/utils/settings_checks.h)
  using sand::utils::s_nan;
  using sand::utils::s_unset_count;
  using sand::utils::s_unset_int;

  /**
   * @brief A group of hits of one view of one station whose wires are adjacent: the wires a particle lights crossing
   *        the view.
   *
   * The coordinate of a wire is n . W0, with n = z x u = (-u_y, u_x) the normal to the wire in the xy plane, u the unit
   * vector from head to tail and W0 its head: the line n . (x, y) = c is the projection of the wire on the plane. The
   * coordinate of the group is the mean over its distinct wires, and its uncertainty (span + 2 max_radius) / sqrt(12)
   * covers a particle anywhere in the cells of the group.
   */
  struct wire_group {
    std::size_t station{0};           ///< Station, by position in z order
    std::size_t view{0};              ///< View in the station
    std::vector<std::size_t> members; ///< Positions of its hits in the input of make_groups(), increasing
    double nx{s_nan};                 ///< x of the normal n = (-u_y, u_x) to the wires
    double ny{s_nan};                 ///< y of the normal to the wires
    double coordinate{s_nan};         ///< Mean of n . W0 over its distinct wires [mm]
    double sigma{s_nan};              ///< Uncertainty of the coordinate [mm]
    double z{s_nan};                  ///< Mean z of its distinct wires [mm]
  };

  /**
   * @brief The groups of adjacent wires of a set of hits.
   *
   * Two hits are in the same group if they are in the same station and view and their wires are the same wire or
   * adjacent (adjacent(), on positions in hits), directly or through other hits of the group. The groups are ordered
   * by station, view, coordinate and first member, so that the order depends on the hits only.
   *
   * @param hits     The hits
   * @param adjacent Whether the wires of two hits, by position in hits, are adjacent; called only for two hits of the
   *                 same station and view on different wires
   * @return The groups
   */
  std::vector<wire_group> make_groups(const std::vector<sand::tracker::kalman::located_hit>& hits,
                                      const std::function<bool(std::size_t, std::size_t)>& adjacent);

} // namespace sand::tracker::seeding
