#pragma once

/**
 * @file wire_calibration.hpp
 * @brief The calibration constants of one wire.
 */

namespace sand::tracker {

  /// What the reconstruction assumes about the response of one wire. Not the parameters of the simulation.
  struct wire_calibration {
    double drift_velocity;  ///< Drift velocity in the cell [mm/ns]
    double wire_velocity;   ///< Speed of the signal along the wire [mm/ns]
    double time_resolution; ///< Total resolution on the measured time [ns], see sand::tracker::tracker_calibration
    double t0;              ///< Fixed offset of the electronics [ns]
  };

} // namespace sand::tracker
