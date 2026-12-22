#pragma once

#include "finding.hpp"

#include <geoinfo/tracker_info.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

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
   * @brief Distance gate: whether a wire is close enough to the predicted crossing of its plane.
   *
   * With c the signed distance of the crossing point from the wire in the wire plane and H its derivative
   * (kalman::wire_position(), the coordinate measured by the wire), the wire passes if
   *
   *     |c| <= rho max_radius + sigmas sqrt(H C H^T)
   *
   * with C the covariance of the state and rho = sqrt(1 + t_n^2), t_n the slope of the track across the wire
   * (n . (tx, ty), n the normal kalman::wire_geometry::normal()): a drift radius r, the distance of closest approach in
   * space, is the distance rho r in the wire plane (kalman::detail::wire_distance()). For a track orthogonal to the
   * planes rho = 1 and the gate is max_radius + sigmas times the error of the position across the wire.
   *
   * @param s          State on the plane of the wire
   * @param w          The wire
   * @param max_radius Maximum drift radius of its cell [mm]
   * @param sigmas     Width of the gate in standard deviations
   */
  bool in_distance_gate(const sand::tracker::kalman::state& s, const sand::tracker::kalman::wire_geometry& w,
                        double max_radius, double sigmas);

  /**
   * @brief Time gate: whether the predicted crossing time is compatible with the crossing-time interval of a hit,
   *        earliest - tolerance <= t <= latest + tolerance (sand::tracker::wire_hit::crossing_interval(), the times at which a particle
   *        can cross the plane of the wire given the TDC).
   * @return false for a NaN time
   */
  bool in_time_gate(double t, double earliest, double latest, double tolerance);

  /// Why a direction of the road stopped
  enum class road_stop {
    tracker_end,        ///< No more planes
    missing_stations,   ///< More than max_missing_stations consecutive stations without a gated hit
    propagation_failed, ///< The propagation failed: track too steep, or stopped in the material
    station_limit,      ///< The walk reached its limit of stations (the first road of road_daf())
  };

  /// A road: the sites with gated hits, and why each direction stopped
  struct road {
    std::vector<sand::tracker::kalman::site> sites; ///< Sites with candidates, increasing z
    road_stop downstream{road_stop::tracker_end};   ///< Why the walk towards larger z stopped
    road_stop upstream{road_stop::tracker_end};     ///< Why the walk towards smaller z stopped
  };

  /**
   * @brief The road around a set of states (the seed, or the smoothed states of a fit).
   *
   * The anchors are sorted by z; the walk starts from the first one (smallest z). Downstream (towards larger z) it
   * visits the planes at or after it in z order, upstream the planes before it in reverse order. On each plane with
   * available hits the current state is propagated to the plane with the session (field and material of the
   * session, hypothesis hyp); the hits of the plane that pass the distance gate and the time gate (in_distance_gate(),
   * in_time_gate() with the predicted time) make a site, each hit with its two side candidates (id: the position of
   * the hit in the store). A plane without gated hit has no site: it is crossed. When the walk passes an anchor, the
   * current state becomes that anchor, whose covariance is the narrower one of a fit.
   *
   * A direction stops: at the end of the planes; when more than max_missing_stations consecutive stations have no
   * gated hit and no anchor is ahead; when a propagation fails and no anchor is ahead (otherwise the walk resumes at
   * the next anchor). Stations are counted when the walk leaves them, those without any plane with hits included.
   * With max_stations > 0 a direction also stops when it enters the station after its first max_stations stations,
   * the station of the start included.
   *
   * @param anchors   States to start from, at least one; their direction is the direction of motion
   * @param planes    The wire planes, ordered by increasing z (plane_list)
   * @param hits      The hits of the window
   * @param available Flag of each hit of the window: whether the road may use it
   * @param kfs       Session
   * @param hyp       Particle hypothesis of the propagation
   * @param cfg       Settings (gates and max_missing_stations)
   * @param max_stations Stations walked at most in each direction, the start station included; 0: no limit
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws std::invalid_argument if there is no anchor, max_stations is negative, or a hit is on a plane that is not
   *         in planes
   */
  road build_road(const std::vector<sand::tracker::kalman::state>& anchors, const plane_list& planes,
                  const window_hits& hits, const std::vector<bool>& available, sand::tracker::kalman::session& kfs,
                  const sand::tracker::kalman::particle_hypothesis& hyp, const road_config& cfg, int max_stations = 0);

  /**
   * @brief The step "road_daf": the road around the seed and the DAF on its hits, repeated from the fit.
   *
   * 1. The road around the seed state with its covariance (seeding::to_kalman_state(seed)), build_road(), limited to
   *    first_stations stations on each side of the seed (0: the whole tracker).
   * 2. The DAF (session::fit(), the settings of the engine) on the sites of the road, ordered along the motion or
   *    against it (dir), with the seed as prior, moved with its covariance to the first site of the fit order
   *    (session::propagate(), field and material): far from the first site, the covariance that the final pass of the
   *    DAF inflates (daf_config::final_prior_scale) would be transported over that distance in every pass, and the
   *    smoother there loses positive definiteness.
   * 3. With passes > 1, the road again around the smoothed states of the fit, over the whole tracker, and a new fit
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
   * @throws std::invalid_argument as seeding::to_kalman_state() for a seed with a direction other than +1 or -1, and
   *         as build_road()
   */
  std::optional<candidate> road_daf(const sand::tracker::seed& seed, const plane_list& planes, const window_hits& hits,
                                    const std::vector<bool>& available, sand::tracker::kalman::session& kfs,
                                    const sand::tracker::kalman::particle_hypothesis& hyp,
                                    sand::tracker::kalman::fit_direction dir, const road_config& cfg);

} // namespace sand::tracker::finding
