#pragma once

#include <tracker_kalman/propagation.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

/**
 * @file tracker_kalman.hpp
 * @brief The global with what every propagation of the tracker shares in a job.
 */

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_kalman
   *
   * \brief The field, the material and the largest step of the propagations of the tracker.
   *
   * The field is that of sand::geoinfo and the material that of sand::tracker::tracker_material: both must be in
   * "globals", with sand::geoinfo::field() configured.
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
     * @brief Read the step, and take the field and the material from their globals.
     * @throws std::invalid_argument on an invalid configuration
     * @throws sand::geoinfo::field_not_configured if sand::geoinfo has no field
     */
    explicit tracker_kalman(const ufw::config& cfg);

    /// The field, the material and the step, for propagate_to_plane()
    const kalman::propagation_setup& propagation() const { return m_propagation; }

   private:
    kalman::propagation_setup m_propagation; ///< Refers to the globals of the field and of the material
  };

} // namespace sand::tracker

UFW_DECLARE_COMPLEX_DATA(sand::tracker::tracker_kalman);
