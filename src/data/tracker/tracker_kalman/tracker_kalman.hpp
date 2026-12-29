#pragma once

#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>

#include <tracker_calibration/tracker_calibration.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

#include <optional>

/**
 * @file tracker_kalman.hpp
 * @brief The global with what every propagation of the tracker shares in a job.
 */

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_kalman
   *
   * \brief The propagation of a state in the tracker, and what a wire is expected to measure.
   *
   * The field is that of sand::geoinfo, the material that of sand::tracker::tracker_material and the constants of the
   * wires those of sand::tracker::tracker_calibration: the three must be in "globals", with sand::geoinfo::field()
   * configured.
   *
   * \par Configuration
   * | Key        | Type     | Unit | Range | Description                                 |
   * |------------|----------|------|-------|---------------------------------------------|
   * | `max_step` | `double` | mm   | > 0   | Largest Runge-Kutta step of the propagation |
   *
   * The key is required, and an unknown key is an error.
   *
   * \code{.json}
   * "sand::tracker::tracker_kalman" : { "max_step" : 50.0 }
   * \endcode
   *
   * See docs/kalman/usage.md, section "Configuration".
   */
  class tracker_kalman : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Read the step, and take the field, the material and the calibration from their globals.
     * @throws std::invalid_argument on an invalid configuration
     * @throws sand::geoinfo::field_not_configured if sand::geoinfo has no field
     */
    explicit tracker_kalman(const ufw::config& cfg);

    /// The field, the material and the step, for propagate_to_plane()
    const kalman::propagation_setup& propagation() const { return m_propagation; }

    /// kalman::propagate_to_plane() with the field, the material and the step of the job
    std::optional<kalman::propagation> propagate_to_plane(const state& from, double z, const particle& particle,
                                                          double radiation_lengths) const;

    /// kalman::expected_tdc() with the calibration of the wire
    kalman::expected_measurement expected_tdc(const state& at_wire, const geoinfo::tracker_info::wire& wire,
                                              int side) const;

   private:
    kalman::propagation_setup m_propagation;  ///< Refers to the globals of the field and of the material
    const tracker_calibration& m_calibration; ///< The global
  };

} // namespace sand::tracker

UFW_DECLARE_COMPLEX_DATA(sand::tracker::tracker_kalman);
