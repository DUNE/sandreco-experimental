#pragma once

#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>

/**
 * @file kalman_wire.hpp
 * @brief The wires of the geometry (sand::geoinfo::tracker_info) as the Kalman library takes them. Part of the
 *        bridge between the tracker types and the Kalman library (sand_tracker_kalman_bridge).
 */

namespace sand::tracker::kalman {

  /// The wire of the geometry as the measurement models take it
  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w);

} // namespace sand::tracker::kalman
