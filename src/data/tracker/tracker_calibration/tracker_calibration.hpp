#pragma once

#include <tracker_calibration/wire_calibration.hpp>

#include <geoinfo/tracker_info.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

#include <vector>

/**
 * @file tracker_calibration.hpp
 * @brief The global with the calibration of the wires of the tracker.
 */

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_calibration
   *
   * \brief The calibration constants of the wires of the tracker, one sand::tracker::wire_calibration per wire.
   *
   * Every wire gets the same constants today, those of the configuration.
   *
   * \par Configuration
   * | Key               | Type     | Unit  | Description                                              |
   * |-------------------|----------|-------|----------------------------------------------------------|
   * | `drift_velocity`  | `double` | mm/ns | Drift velocity in the cell, positive                     |
   * | `wire_velocity`   | `double` | mm/ns | Speed of the signal along the wire, positive             |
   * | `time_resolution` | `double` | ns    | Total resolution on the measured time, positive (*)      |
   * | `t0`              | `double` | ns    | Fixed offset of the electronics                          |
   *
   * (*) TDC resolution and intrinsic spatial resolution divided by the drift velocity, in quadrature. The present
   * digitizations smear only the TDC: with them it is their `sigma_tdc`.
   *
   * Every key is required, and an unknown key is an error.
   *
   * \code{.json}
   * "sand::tracker::tracker_calibration" : {
   *   "drift_velocity" : 0.05, "wire_velocity" : 200.0, "time_resolution" : 3.5, "t0" : 0.0
   * }
   * \endcode
   */
  class tracker_calibration : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the table of the wires of sand::geoinfo.
     * @throws std::invalid_argument on an invalid configuration
     */
    explicit tracker_calibration(const ufw::config& cfg);

    /**
     * @brief The constants of a wire.
     * @param wire A wire of the tracker of sand::geoinfo
     * @throws std::out_of_range if the wire is not one of them
     */
    const wire_calibration& at(const geoinfo::tracker_info::wire& wire) const;

   private:
    const geoinfo::tracker_info& m_tracker; ///< Gives the index of a wire
    std::vector<wire_calibration> m_wires;  ///< One row per wire, at its wire_place::wire_index
  };

} // namespace sand::tracker

UFW_DECLARE_COMPLEX_DATA(sand::tracker::tracker_calibration);
