#pragma once

#include <kalman/daf.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

#include <geoinfo/tracker_info.hpp>
#include <particle_table/particle_table.hpp>

#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/track.h>

#include <cstddef>
#include <functional>
#include <string>

/**
 * @file track_conversion.hpp
 * @brief Conversions between the track of the Kalman library (sand::tracker::kalman::track) and the track of the
 *        tracker (sand::tracker::track), the persistent one; the conversions of the seed (sand::tracker::seed) and
 *        its quality, seed_quality(). Part of the engine layer (sand_tracker_kalman_engine).
 *
 * The Kalman track is internal to the library: candidates with a wire geometry and a TDC, and the fit result in the
 * order of the fit. The tracker track holds keys into the `tracker_hits` store and the fit result along the motion.
 * The conversions link the two through one convention: the id of a candidate (measurement_candidate::id) is the
 * position of its hit in the `tracker_hits` store, which is the position of the digit, since the store holds one hit
 * per digit in digit order.
 *
 * See docs/kalman/usage.md, sections "Conversion to tracker::track" and "Seeds".
 */

namespace sand::tracker::kalman {

  /// The fit direction of the Kalman library as stored in sand::tracker::track
  sand::tracker::track::fit_direction to_tracker_direction(fit_direction dir);

  /// The fit direction stored in sand::tracker::track as the Kalman library takes it
  fit_direction to_kalman_direction(sand::tracker::track::fit_direction dir);

  /// The status of a fit as stored in sand::tracker::track
  sand::tracker::track::fit_status to_tracker_status(daf_status status);

  /**
   * @brief A Kalman track that was not fitted (for example from the track finder) as a tracker track.
   *
   * Sites with their z and hits, in the order of the motion; status not_fitted and NaN in all the fit quantities; no
   * hypothesis summary.
   *
   * @param trk         The track; its fit result is not used
   * @param fit_hypothesis PDG code of the mass hypothesis of the track; its absolute value is stored
   * @param z_direction Sign of p_z along the motion: +1 or -1
   * @param order       Order of trk.sites with respect to the motion: along it, or against it (the sites are then
   *                    stored reversed)
   * @param hits        The `tracker_hits` store: the id of each candidate is the position of its hit in it
   * @throws std::invalid_argument if fit_hypothesis is zero, z_direction is not +1 or -1, or a side is not +1 or -1
   * @throws std::out_of_range if the id of a candidate is not the position of a hit in the store
   */
  sand::tracker::track to_tracker_track(const track& trk, int fit_hypothesis, int z_direction, fit_direction order,
                                        const sand::tracker::tracker_hits& hits);

  /**
   * @brief A fitted Kalman track, whatever the outcome of the fit, as a tracker track.
   *
   * Always gives a track: with an ok outcome, the fit quantities (smoothed states with their covariance, chi2, ndf,
   * and, for each candidate, its weight, residual, resolved drift radius and pull); with a failed outcome, its status
   * and reason, and NaN in the fit quantities, as for a track that was not fitted.
   *
   * The sites are stored in the order of the motion: for a fit against the motion the sites, and the states, weights
   * and residuals of the result, are reversed. Each candidate is a hit_on_track, the two sides of a wire included.
   *
   * The track gets one hypothesis summary (track::hypotheses), the one of its fit: status, reason, chi2, ndf, and q/p
   * and its standard deviation on the first site along the motion (NaN if the fit failed). Summaries of fits with
   * other hypotheses are added with add_hypothesis_fit().
   *
   * For each candidate, on the smoothed state s of its site and with the calibration cal:
   * - drift radius: v_d (TDC - t - L / v_w - t0), t the time of s and L the distance of the closest approach from the
   *   readout end (detail::wire_distance());
   * - pull: residual / sqrt(V - H C H^T), V = time_resolution^2, C the covariance of s and H the derivative of
   *   wire_time() on s; NaN if V - H C H^T is not positive.
   *
   * @param trk         The track after the fit: trk.fit is used only if the outcome is ok
   * @param outcome     Outcome of the fit (daf_fit() or session::fit())
   * @param fit_hypothesis PDG code of the mass hypothesis of the fit (the one of trk.hypothesis); its absolute value
   *                    is stored
   * @param z_direction Sign of p_z along the motion (the direction of the seed): +1 or -1
   * @param dir         Direction of the fit, the one given to daf_fit() or session::fit()
   * @param hits        The `tracker_hits` store: the id of each candidate is the position of its hit in it
   * @param cal         Reconstruction calibration of the fit (engine::calibration() or session::calibration())
   * @throws std::invalid_argument if fit_hypothesis is zero, z_direction is not +1 or -1 or a side is not +1 or -1,
   *         or, with an ok outcome,
   *         if dir or z_direction is not the one of the fit result, or the result does not have one state per site
   *         and one weight and residual per candidate
   * @throws std::out_of_range if the id of a candidate is not the position of a hit in the store
   */
  sand::tracker::track to_tracker_track(const track& trk, const daf_outcome& outcome, int fit_hypothesis,
                                        int z_direction, fit_direction dir, const sand::tracker::tracker_hits& hits,
                                        const reco_calibration& cal);

  /**
   * @brief Add to a tracker track the summary of another fit of its sites, with another mass hypothesis.
   *
   * The summary (sand::tracker::track::hypothesis_fit) has the status and reason of the outcome and, if the fit
   * succeeded, its chi2 and ndf and q/p with its standard deviation at the start of the track, the first site along
   * the motion: states.front() of a fit along the motion, states.back() of a fit against it. The fit may be in
   * either direction, whatever the direction of the fit stored in the track. Nothing here chooses between the
   * hypotheses.
   *
   * @param t              The tracker track, from to_tracker_track()
   * @param trk            The Kalman track of the other fit: the same sites as t, in the order of its fit
   * @param outcome        Outcome of the other fit
   * @param fit_hypothesis PDG code of the mass hypothesis of the other fit (the one of trk.hypothesis); its absolute
   *                       value is stored
   * @throws std::invalid_argument if the code is zero, is the fit hypothesis of t or already has a summary in t; if
   *         the sites of trk are not those of t (number, z and number of candidates, in the order of the fit, or in
   *         either order for a failed fit); or, for a fit that succeeded, if the result does not have one state per
   *         site or its direction of p_z is not t.z_direction
   */
  void add_hypothesis_fit(sand::tracker::track& t, const track& trk, const daf_outcome& outcome, int fit_hypothesis);

  /// Weights of the first pass of a refit, for to_kalman_track()
  enum class refit_weights {
    configured, ///< Those of the configuration of the fit (daf_config::initial_weights): track::initial_weights empty
    stored,     ///< The weights stored in the tracker track: track::initial_weights filled
  };

  /// The wire of a hit, as the measurement models take it
  using wire_lookup = std::function<wire_geometry(const sand::tracker::hit&)>;

  /**
   * @brief A tracker track as a Kalman track, ready for a refit.
   *
   * The sites in the order of the fit stored in the track (to_kalman_direction(trk.direction)): along the motion, or
   * reversed for a fit against the motion. One candidate per hit_on_track, with the wire of its hit, the TDC of the
   * hit, its side and, as id, the position of the hit in the store. The fit result is empty.
   *
   * With refit_weights::stored the weights of the track become the initial weights (track::initial_weights), in the
   * order of the sites of the fit. Refitting with the seed, the direction and the settings of the first fit gives
   * back its result, with refit_weights::configured; with refit_weights::stored, the fit starts from its own weights.
   *
   * @param trk     The tracker track
   * @param hits    The `tracker_hits` store the keys of the track point into
   * @param wire_of The wire of a hit
   * @param hyp     Particle hypothesis of the refit
   * @param weights Initial weights of the refit
   * @throws std::out_of_range if a key is not the position of a hit in the store
   * @throws std::invalid_argument if trk.fit_hypothesis is not positive, or, with refit_weights::stored, if a weight
   *         of the track is NaN (a track not fitted)
   */
  track to_kalman_track(const sand::tracker::track& trk, const sand::tracker::tracker_hits& hits,
                        const wire_lookup& wire_of, const particle_hypothesis& hyp, refit_weights weights);

  /**
   * @brief A tracker track as a Kalman track, ready for a refit: the wires from the geometry, the particle hypothesis
   * from the particle table.
   *
   * As the other overload, with the wire of each hit geo.wire_at(hit.channel()) and the hypothesis
   * hypothesis_from_pdg(table, trk.fit_hypothesis). The hypothesis takes the mass and |q| of the code only, so the
   * code without sign is enough: the sign of the charge is in the q/p of the states.
   *
   * @throws std::invalid_argument if trk.fit_hypothesis is not positive, and as hypothesis_from_pdg() and the other
   *         overload
   */
  track to_kalman_track(const sand::tracker::track& trk, const sand::tracker::tracker_hits& hits,
                        const sand::geoinfo::tracker_info& geo, const sand::particle_table& table,
                        refit_weights weights);

  /// The wire of the geometry as the measurement models take it
  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w);

  /**
   * @brief The smoothed state of a site of a tracker track, as a Kalman state (for example the seed of a refit).
   * @param trk  The tracker track
   * @param site Position of the site, in the order of the motion
   * @throws std::invalid_argument if the track is not fitted
   * @throws std::out_of_range if there is no such site
   */
  state to_kalman_state(const sand::tracker::track& trk, std::size_t site);

  /**
   * @brief The particle hypothesis of the time of a seed: massless, |q| = 1, so that the time of flight between two
   *        planes is at beta = 1 (path length / c).
   *
   * The time T of a seed is the crossing time at its plane z; its time on another plane follows with this
   * hypothesis. Every seeder and seed_quality() use it, so that the time of a seed means the same whoever made it.
   */
  inline constexpr particle_hypothesis s_seed_time_hypothesis{0., 1.};

  /**
   * @brief The state of a seed as a Kalman state: z, direction (z_direction), parameters and covariance, with the
   *        same layout table as the tracks.
   * @param s The seed
   * @throws std::invalid_argument if the z_direction of the seed is not +1 or -1
   */
  state to_kalman_state(const sand::tracker::seed& s);

  /**
   * @brief Write a Kalman state into a seed: z, z_direction, state and covariance. Nothing else of the seed changes.
   * @param s  The seed
   * @param st The state, on the plane of the seed
   * @throws std::invalid_argument if the direction of the state is not +1 or -1
   */
  void set_seed_state(sand::tracker::seed& s, const state& st);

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
   * (session::propagate_in_field(), s_seed_time_hypothesis: no material, no energy loss, no multiple scattering);
   * the measured TDC is compared with the model of the fit, kalman::wire_time() with the calibration of the session,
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
   * @param s       The seed: state on its plane z, direction z_direction, hits
   * @param hits    The `tracker_hits` store the keys of the seed point into
   * @param wire_of The wire of a hit
   * @param kf      Session: field, Runge-Kutta settings and calibration
   * The failures that depend on the data are returned, not thrown, as for daf_fit(): a propagation to the plane of a
   * wire that fails (seed_quality_status::propagation_failed, for example a state too steep for the propagator) or a
   * residual that is not finite (seed_quality_status::residual_not_finite). The result then has the status, a reason
   * naming the hit, chi2 NaN and ndf 0. The errors of the call (the seed, the keys, the session) still throw.
   *
   * @return The status; chi2 and ndf if ok()
   * @throws std::invalid_argument if the seed has fewer than 7 hits (ndf < 1), a hit twice, a state that is not
   *         finite or a z_direction that is not +1 or -1
   * @throws std::out_of_range if a key of the seed is not the position of a hit in the store
   * @throws std::logic_error if the session is unbound
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const wire_lookup& wire_of, session& kf);

  /**
   * @brief Quality of a seed, with the wires from the geometry: seed_quality() with the wire of
   *        geo.wire_at(hit.channel()).
   * @throws as seed_quality(); ufw::exception (from sand::geoinfo::tracker_info::wire_at()) if the channel of a hit
   *         is not a wire of the geometry. wire_at() searches the stations: a caller that evaluates many seeds can
   *         give a faster wire_lookup to the other overload.
   */
  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, session& kf);

} // namespace sand::tracker::kalman
