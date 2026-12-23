#pragma once

#include <tracker/track.h>

#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/kalman/track.hpp>

/**
 * @file hypothesis_summary.hpp
 * @brief The summary of a fit for one mass hypothesis (sand::tracker::track::hypothesis_fit): its composition, used
 *        by to_tracker_track() for the fit of the track and by add_hypothesis_fit() for the fits of the other
 *        hypotheses. Part of the bridge between the tracker types and the Kalman library (kalman_bridge/ of
 *        sand_tracker_kalman_engine). See docs/kalman/usage.md, section "Conversion to tracker::track".
 */

namespace sand::tracker::kalman {

  /**
   * @brief The code of a mass hypothesis as sand::tracker::track stores it: the absolute value of the PDG code.
   * @param fit_hypothesis PDG code of the hypothesis, with or without sign
   * @throws std::invalid_argument if the code is zero
   */
  int stored_hypothesis(int fit_hypothesis);

  /**
   * @brief The summary of a fit of a Kalman track with one hypothesis: the status and the reason of the outcome and,
   *        if the fit succeeded, its chi2 and ndf, and q/p with its standard deviation on the first site along the
   *        motion, states.front() for a fit along the motion and states.back() against it.
   * @param trk     The Kalman track after the fit: trk.fit is used only if the outcome is ok
   * @param outcome Outcome of the fit
   * @param code    Code of the hypothesis as stored (stored_hypothesis())
   */
  sand::tracker::track::hypothesis_fit hypothesis_summary(const track& trk, const daf_outcome& outcome, int code);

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

} // namespace sand::tracker::kalman
