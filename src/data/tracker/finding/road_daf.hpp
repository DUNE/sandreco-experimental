#pragma once

#include "finding.hpp"

#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/kalman/particle.hpp>
#include <kalman_engine/kalman/session.hpp>
#include <kalman_engine/kalman/state.hpp>
#include <kalman_engine/kalman/track.hpp>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

/**
 * @file road_daf.hpp
 * @brief The first algorithm-specific step of the track finder (key `algorithm` = "road_daf"): a road around the seed,
 *        plane by plane upstream and downstream, then the DAF on the hits of the road, optionally repeated from the
 *        fitted track.
 *
 * See docs/tracker/pattern_recognition.md, section "Track finding".
 */

namespace sand::tracker::finding {

  /**
   * @brief The wire planes of the tracker that a road walks: the planes of sand::geoinfo, ordered by z, the k-th being
   *        sand::geoinfo::tracker_info::get_plane_by_z_order(k), so that a hit is on planes[place.plane_along_z]. A
   *        road reads the z of a plane and the position of its station along z (plane::station_index).
   *
   * A view for one call: the list does not own the planes, which belong to the geometry, and is valid only while the
   * geometry is alive. Its holder builds it where it is used (in run() of the module, for each event) and does not
   * keep it.
   */
  using plane_list = std::vector<const sand::geoinfo::tracker_info::plane*>;

  /**
   * @brief Settings of the road (keys of sand::tracker::tracker_track_finder).
   *
   * No defaults: every member starts not set (NaN, or s_unset_int), which fails check(), and comes from a key of the
   * configuration of the module.
   */
  struct road_config {
    double sigmas{s_nan};         ///< Width of the distance gate in standard deviations of the prediction, > 0
    double time_tolerance{s_nan}; ///< Tolerance of the time gate [ns], >= 0
    /// A direction stops after more consecutive stations without a gated hit, >= 0
    int max_missing_stations{s_unset_int};
    int passes{s_unset_int}; ///< Roads and fits in all: 1 = one road from the seed, 2 = again from the fit, >= 1
    /// Stations walked on each side of the seed by the first road, the seed station included; 0: no limit. With a
    /// limit, passes must be at least 2, so that the second road extends the track over the whole tracker
    int first_stations{s_unset_int};
  };

  /**
   * @brief The first problem of a road configuration: a value out of its range (NaN or s_unset_int included) or
   *        first_stations > 0 with passes < 2. The message names the keys of sand::tracker::tracker_track_finder.
   * @return Nothing if the configuration is valid
   */
  std::optional<std::string> check(const road_config& cfg);

  /**
   * @brief The step "road_daf": the road around the seed and the DAF on its hits, repeated from the fit.
   *
   * 1. The road around the seed state with its covariance (seeding::to_kalman_state(seed)), limited to first_stations
   *    stations on each side of the seed (0: the whole tracker). From the plane of the seed (the first at or after its
   *    z) the road walks the planes downstream, and upstream from the plane before it. On each plane with available
   *    hits the state is propagated to the plane with the session (field and material of the session, hypothesis
   *    hyp); the hits of the plane that pass the distance gate and the time gate make a site, each hit with its two
   *    side candidates (id: the position of the hit in the store). A plane without gated hit has no site. The distance
   *    gate: |c| <= rho max_radius + sigmas sqrt(H C H^T), with c the signed distance of the predicted crossing from
   *    the wire in the wire plane and H its derivative (kalman::wire_position()), C the covariance of the state and
   *    rho = sqrt(1 + t_n^2), t_n the slope of the track across the wire (a drift radius r is the distance rho r in the
   *    wire plane). The time gate: sand::tracker::in_closed_interval() of the predicted time with the crossing interval
   *    of the hit and time_tolerance. A direction stops at the end of the planes, when more than max_missing_stations
   *    consecutive stations have no gated hit, when a propagation fails, or, with a limit, when it enters the station
   *    after its first first_stations stations (the station of the seed included); the reason is in the debug log.
   * 2. The DAF (session::fit(), the settings of the engine) on the sites of the road, ordered along the motion or
   *    against it (dir), with the seed as prior, moved with its covariance to the first site of the fit order
   *    (session::propagate(), field and material): far from the first site, the covariance that the final pass of the
   *    DAF inflates (daf_config::final_prior_scale) would be transported over that distance in every pass, and the
   *    smoother there loses positive definiteness.
   * 3. With passes > 1, the road again around the smoothed states of the fit, over the whole tracker (when it passes
   *    a state the walk takes it as the current state, and a direction stops for missing stations or a failed
   *    propagation only with no state ahead, resuming at the next state otherwise), and a new fit
   *    whose prior is the smoothed state of the previous fit closest to the new first site, moved there; up to passes
   *    roads in all. It stops early if a road has the same hits as the previous one (the fit would be the same), or
   *    if a fit fails: the result is then the last successful fit.
   *
   * Why the first road is short and the later priors come from the fit: q/p of a seed is known to about 100% (a
   * triplet has a short lever arm), and moved over the whole tracker the seed is a prior too wide in the bending
   * plane, from which the DAF converges to a wrong curvature that fits a fraction of the hits
   * (docs/tracker/pattern_recognition.md, section "Track finding"). A fit of the few stations around the seed
   * measures q/p well enough to make the road and the fit of the whole track; the final pass of the DAF inflates
   * every prior (final_prior_scale), so the hits of the first fit are not counted twice.
   *
   * @return The candidate of the last successful fit, or of the first fit if it failed (also when the seed cannot be
   *         moved to the first site: outcome propagation_failed); nothing if the first road has
   *         fewer than 7 sites (6 parameters: no degree of freedom)
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws std::invalid_argument as seeding::to_kalman_state() for a seed with a direction other than +1 or -1, and if
   *         a hit is on a plane that is not in planes
   */
  std::optional<candidate> road_daf(const sand::tracker::seed& seed, const plane_list& planes, const window_hits& hits,
                                    const std::vector<bool>& available, sand::tracker::kalman::session& kfs,
                                    const sand::tracker::kalman::particle_hypothesis& hyp,
                                    sand::tracker::kalman::fit_direction dir, const road_config& cfg);

} // namespace sand::tracker::finding
