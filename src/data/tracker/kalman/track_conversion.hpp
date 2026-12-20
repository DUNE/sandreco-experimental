#pragma once

#include <kalman/daf.hpp>
#include <kalman/measurement.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

#include <geoinfo/tracker_info.hpp>

#include <tracker/hit.h>
#include <tracker/track.h>

#include <array>

/**
 * @file track_conversion.hpp
 * @brief Conversions between the track of the Kalman library (sand::tracker::kalman::track) and the track of the
 *        tracker (sand::tracker::track), the persistent one, and the copy of a state into and out of the arrays of a
 *        stored state (track site and seed). Part of the engine layer (sand_tracker_kalman_engine).
 *
 * The Kalman track is internal to the library: candidates with a wire geometry and a TDC, and the fit result in the
 * order of the fit. The tracker track holds keys into the `tracker_hits` store and the fit result along the motion.
 * The conversions link the two through one convention: the id of a candidate (measurement_candidate::id) is the
 * position of its hit in the `tracker_hits` store, which is the position of the digit, since the store holds one hit
 * per digit in digit order.
 *
 * The seed (sand::tracker::seed) is converted by the seed library (seeding/seed_fit_interface.hpp) with the state
 * copy of this file. See docs/kalman/usage.md, sections "Conversion to tracker::track" and "Seeds".
 */

namespace sand::tracker::kalman {

  /// The fit direction of the Kalman library as stored in sand::tracker::track
  sand::tracker::track::fit_direction to_tracker_direction(fit_direction dir);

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
   * - drift radius: drift_radius() of s and the TDC, v_d (TDC - t - L / v_w - t0);
   * - pull: residual / sqrt(V - H C H^T), V = reco_calibration::time_variance(), C the covariance of s and H the
   *   derivative of wire_time() on s; NaN if V - H C H^T is not positive.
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

  /// The wire of the geometry as the measurement models take it
  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w);

  /**
   * @brief Write the parameters and the covariance of a Kalman state into the arrays of a stored state, those of
   *        sand::tracker::track::site and sand::tracker::seed, through the table of the two layouts.
   * @param st         The state; its z and direction are not written
   * @param values     The parameters, indexed by sand::tracker::track::state_index
   * @param covariance The covariance, lower triangle by rows (sand::tracker::track::covariance_index())
   */
  void write_stored_state(const state& st, std::array<double, sand::tracker::track::state_size>& values,
                          std::array<double, sand::tracker::track::covariance_size>& covariance);

  /**
   * @brief Read the parameters and the covariance of a stored state into a Kalman state: the inverse of
   *        write_stored_state(), bit for bit.
   * @param values     The parameters, indexed by sand::tracker::track::state_index
   * @param covariance The covariance, lower triangle by rows (sand::tracker::track::covariance_index())
   * @param st         The state: its parameters and covariance are written, its z and direction are not changed
   */
  void read_stored_state(const std::array<double, sand::tracker::track::state_size>& values,
                         const std::array<double, sand::tracker::track::covariance_size>& covariance, state& st);

} // namespace sand::tracker::kalman
