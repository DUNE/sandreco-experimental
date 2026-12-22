#pragma once

#include <common/utils/settings_checks.h>

/**
 * @file drift_model.hpp
 * @brief Relation between drift distance and drift time in a cell (x-t relation).
 *
 * The only place where the relation is written: the wire models of measurement.hpp and their callers use the one of
 * reco_calibration::drift. See docs/kalman/measurement_update.md, section "Measurement prediction h".
 */

namespace sand::tracker::kalman {

  /**
   * @brief Relation between drift distance and drift time in a cell (x-t relation), today linear: constant velocity.
   *
   * A drift radius is a distance, so it is not negative. The relation is also defined for a negative one, as an odd
   * function: time(-r) = -time(r), radius(-t) = -radius(t), and the slope is even. wire_time() needs it: its drift term
   * is side * time(d) with d the signed distance, equal to time(|d|) with the right left-right hypothesis and to
   * -time(|d|) with the wrong one.
   *
   * Precondition of every function: velocity > 0 (not checked here: the owner of the settings, the engine, checks them
   * with check(const reco_calibration&)). No function fails or bounds its result to the size of a cell.
   */
  struct drift_model {
    double velocity{sand::utils::s_nan}; ///< Drift velocity v_d [mm/ns]; NaN (not set) until the configuration sets it

    /**
     * @brief Drift time for a drift radius.
     * @param radius Drift radius [mm]; a negative value gives -time(-radius)
     * @return The drift time [ns], radius / v_d: 0 at radius 0, and increasing with the radius
     */
    double time(double radius) const { return radius / velocity; }

    /**
     * @brief Drift radius for a drift time: the inverse of time(), up to rounding.
     * @param time Drift time [ns]; a negative value gives -radius(-time)
     * @return The drift radius [mm], v_d * time
     */
    double radius(double time) const { return time * velocity; }

    /**
     * @brief Slope of the x-t relation: the derivative of time() with respect to the radius.
     *
     * Used by the derivative row H of wire_time().
     *
     * @param radius Drift radius [mm]; a negative value gives the slope at -radius. The slope of the linear relation
     *               does not depend on it
     * @return The slope [ns/mm], 1 / v_d
     */
    double dtime_dradius([[maybe_unused]] double radius) const { return 1. / velocity; }
  };

} // namespace sand::tracker::kalman
