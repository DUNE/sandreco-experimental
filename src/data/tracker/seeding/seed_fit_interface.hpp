#pragma once

#include <tracker/wire_hit.h>
#include <tracker/seed.h>

#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>

#include <functional>
#include <string>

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

  /// The wire of a hit, as the measurement models take it
  using wire_lookup = std::function<kalman::wire_geometry(const sand::tracker::wire_hit&)>;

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

  /// Outcome of seed_quality(): the failures that depend on the data, not on how the function is called.
  enum class seed_quality_status {
    ok,                  ///< chi2 and ndf are valid
    propagation_failed,  ///< The propagation of the state to the plane of a wire failed (a track too steep, ...)
    residual_not_finite, ///< The residual of a hit is not finite (a TDC that is not finite, ...)
  };

  /// Quality of a seed against its hits: see seed_quality()
  struct seed_quality_result {
    seed_quality_status status{seed_quality_status::ok}; ///< What happened
    std::string reason;                                  ///< Explanation of a failure (with the hit), empty if ok
    double chi2{0.}; ///< Sum over the hits of the squared TDC residual over the measurement variance; NaN on failure
    int ndf{0};      ///< Number of hits minus 6, at least 1; 0 on failure

    /// Whether chi2 and ndf are valid
    bool ok() const { return status == seed_quality_status::ok; }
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
   * The failures that depend on the data are returned, not thrown, as for kalman::daf_fit(): a propagation to the
   * plane of a wire that fails (seed_quality_status::propagation_failed, for example a state too steep for the
   * propagator) or a residual that is not finite (seed_quality_status::residual_not_finite). The result then has the
   * status, a reason naming the hit, chi2 NaN and ndf 0. The errors of the call (the seed, the keys, the session)
   * still throw.
   *
   * @param s       The seed: state on its plane z, direction z_direction, hits
   * @param hits    The `tracker_hits` store the keys of the seed point into
   * @param wire_of The wire of a hit
   * @param kf      Session: field, Runge-Kutta settings and calibration
   * @return The status; chi2 and ndf if ok()
   * @throws std::invalid_argument if the seed has fewer than 7 hits (ndf < 1), a hit twice, a state that is not
   *         finite or a z_direction that is not +1 or -1
   * @throws std::out_of_range if a key of the seed is not the position of a hit in the store
   * @throws std::logic_error if the session is unbound
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const wire_lookup& wire_of, kalman::session& kf);

  /**
   * @brief Quality of a seed, with the wires from the geometry: seed_quality() with the wire of
   *        geo.wire_at(hit.channel()).
   * @throws as seed_quality(); ufw::exception (from sand::geoinfo::tracker_info::wire_at()) if the channel of a hit
   *         is not a wire of the geometry. wire_at() searches the stations: a caller that evaluates many seeds can
   *         give a faster wire_lookup to the other overload.
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, kalman::session& kf);

} // namespace sand::tracker::seeding
