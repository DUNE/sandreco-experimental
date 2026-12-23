#pragma once

#include <tracker/wire_hit.h>
#include <tracker/seed.h>

#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/kalman/measurement.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <kalman_engine/kalman/particle.hpp>
#include <kalman_engine/kalman/session.hpp>
#include <kalman_engine/kalman/state.hpp>

#include <string>
#include <vector>

/**
 * @file seed_fit_interface.hpp
 * @brief The seed (sand::tracker::seed) as the Kalman fit takes it: its state as a Kalman state and back, the time
 *        hypothesis of a seed and its quality, seed_quality(), the only source of the chi2 and ndf of a seed.
 *
 * The seed is the contract between the seeders and the fit; these functions belong to the seed library, which every
 * seeder and the track finding link. The copy of the parameters and covariance goes through the table of the two
 * layouts of the conversions (kalman_bridge/track_conversion.hpp, write_stored_state() and read_stored_state()), the
 * one place that checks it. See docs/kalman/usage.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  /**
   * @brief The particle hypothesis of the time of a seed: massless, |q| = 1, so that the time of flight between two
   *        planes is at beta = 1 (path length / c).
   *
   * The time T of a seed is the crossing time at its plane z; its time on another plane follows with this
   * hypothesis. Every seeder and seed_quality() use it, so that the time of a seed means the same whoever made it.
   */
  inline constexpr kalman::particle_hypothesis s_seed_time_hypothesis{0., 1.};
  // The precondition of the library on a hypothesis (particle_hypothesis), which it does not check
  static_assert(s_seed_time_hypothesis.abs_charge > 0. && s_seed_time_hypothesis.mass >= 0.,
                "s_seed_time_hypothesis must have abs_charge > 0 and mass >= 0");

  /**
   * @brief The state of a seed as a Kalman state: z, direction (z_direction), parameters and covariance, with the
   *        same layout table as the tracks.
   * @param s The seed
   * @throws std::invalid_argument if the z_direction of the seed is not +1 or -1
   */
  kalman::state to_kalman_state(const sand::tracker::seed& s);

  /**
   * @brief Write a Kalman state into a seed: z, z_direction, state and covariance. Nothing else of the seed changes.
   * @param s  The seed
   * @param st The state, on the plane of the seed
   * @throws std::invalid_argument if the direction of the state is not +1 or -1
   */
  void set_seed_state(sand::tracker::seed& s, const kalman::state& st);

  /// Quality of a seed against its hits: see seed_quality()
  struct seed_quality_result {
    std::string reason; ///< Explanation of a failure that depends on the data (with the hit), empty if ok
    double chi2{0.}; ///< Sum over the hits of the squared TDC residual over the measurement variance; NaN on failure
    int ndf{0};      ///< Number of hits minus 6, at least 1; 0 on failure

    /// Whether chi2 and ndf are valid
    bool ok() const { return reason.empty(); }
  };

  /**
   * @brief Quality of a seed: the chi2 of its hits with the measurement model and variance of the fit, the state
   *        taken as exact. The only definition of the chi2 and ndf stored in a seed (include/tracker/seed.h).
   *
   * For each hit of the seed: the state of the seed is propagated in the field to the plane of the wire
   * (kalman::session::propagate_in_field(), s_seed_time_hypothesis: no material, no energy loss, no multiple
   * scattering); the measured TDC is compared with the model of the fit, kalman::wire_time() with the calibration of
   * the session,
   *
   *     r = TDC - (t + L / v_w + |d| / v_d + t0_offset)
   *
   * with |d| the unsigned distance between the trajectory and the wire: the side of wire_time() is the sign of d of
   * the state, so no left-right choice is made. Equivalently, the drift radius of the TDC, given the time of the
   * state, is compared with |d|. The variance is the one of the DAF, time_resolution^2 of the calibration:
   *
   *     chi2 = sum_hits r^2 / time_resolution^2,   ndf = hits - 6 (x, y, tx, ty, q/p, t)
   *
   * The covariance of the seed is not used: the state is exact, and the chi2 has no term for its uncertainty nor
   * for the multiple scattering between the seed plane and the wires.
   *
   * The failures that depend on the data are returned, not thrown, as for kalman::daf_fit(): a propagation to the plane
   * of a wire that fails (for example a state too steep for the propagator) or a residual that is not finite (a TDC
   * that is not finite). The result then has a reason naming the hit and the failure, chi2 NaN and ndf 0. The errors of
   * the call (the seed, the keys, the session) still throw.
   *
   * @param s    The seed: state on its plane z, direction z_direction, hits
   * @param hits The hits of the seed with their wires (kalman::make_located_hit()), one per key of s.hits and in the
   *             same order: the chi2 is summed in that order
   * @param kf   Session: field, Runge-Kutta settings and calibration
   * @return chi2 and ndf if ok(), the reason of the failure otherwise
   * @throws std::invalid_argument if the seed has fewer than 7 hits (ndf < 1), a hit twice, a state that is not
   *         finite or a z_direction that is not +1 or -1, or if the hits are not one per key of the seed in its order
   *         (located_hit::hit against the position of the key)
   * @throws std::logic_error if the session is unbound
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s,
                                   const std::vector<sand::tracker::kalman::located_hit>& hits, kalman::session& kf);

  /**
   * @brief Quality of a seed, with the wires from the geometry: seed_quality() on the hits of the keys of the seed,
   *        built with kalman::make_located_hit().
   * @param s    The seed
   * @param hits The `tracker_hits` store the keys of the seed point into
   * @param geo  The tracker of the geometry
   * @param kf   Session
   * @throws std::out_of_range if a key of the seed is not the position of a hit in the store
   * @throws ufw::exception (from sand::geoinfo::tracker_info::wire_at()) if the channel of a hit is not a wire of the
   *         geometry. wire_at() searches the stations: a caller that has the located hits already, as the triplet
   *         seeder, gives them to the other overload.
   * @throws as the other overload
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, kalman::session& kf);

} // namespace sand::tracker::seeding
