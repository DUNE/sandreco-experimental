#pragma once

#include "utilities/bending_frame.hpp"
#include "utilities/seed_time_fit.hpp"
#include "utilities/station_points.hpp"
#include "utilities/wire_groups.hpp"

#include <common/timerange.h>
#include <geoinfo/tracker_info.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <tracker/wire_hit.h>
#include <tracker/seed.h>

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

/**
 * @file triplet_seeding.hpp
 * @brief The triplet seeder of the tracker: triplets of station points with a circle in the bending plane, their
 *        settings, and build_triplet_seeds(), which chains the steps on the hits of a time window (groups, station
 *        points and the time fit of the seeding utilities, utilities/, the triplets of this file, quality, covariance).
 *
 * The global sand::tracker::seeding::seed_builder (seed_builder.hpp) holds the settings of the job and
 * calls build_triplet_seeds(); the module sand::tracker::seed_finder and the reseeding of the track finder
 * (sand::tracker::tracker_track_finder) both use it: one code and one configuration for both, so that the seeds of the
 * reseeding are those that the seed finder would make on the same hits. The circle is checked on its own by the
 * standalone test tracker_triplet_seeding. See docs/tracker/pattern_recognition.md, sections "Seeds" and "Track
 * finding".
 */

/**
 * @namespace sand::tracker::seeding::triplets
 * @brief The triplet seeder: everything that depends on triplets of stations, on top of the parts common to the
 *        seeders in sand::tracker::seeding (utilities/).
 */

namespace sand::tracker::seeding::triplets {

  /// Settings of the triplets (keys `triplets.*` of sand::tracker::seeding::seed_builder); NaN or s_unset_int: not set.
  struct triplet_config {
    double max_slope{s_nan};     ///< Largest |dv/dw| between two points of a triplet, in the bending plane, > 0
    double max_line_chi2{s_nan}; ///< Largest chi2 of the line through the three points in the non-bending plane, > 0
    /// Stations skipped at most between the first and last station, >= 0 (above 1: not studied)
    int max_gap{s_unset_int};
  };

  /**
   * @brief Check the settings of the triplets.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid
   */
  std::optional<std::string> check(const triplet_config& cfg);

  /**
   * @brief Three station points, upstream to downstream, the circle through them and the state it gives.
   */
  struct triplet {
    std::array<std::size_t, 3> points{}; ///< The points, by position in their input, upstream to downstream
    double line_chi2{s_nan};             ///< chi2 of the line in the non-bending plane
    sand::tracker::kalman::state state;  ///< State on the plane z_seed from the circle and the line; T not set (0)
  };

  /**
   * @brief The state of three points: circle in the bending plane, straight line in the non-bending coordinate
   *        versus the arc length.
   *
   * The circle through the three points projected on the plane (w, v) gives the direction at the last point and the
   * radius R; the momentum transverse to B is kappa |q| |B| R with kappa = CLHEP::c_light * CLHEP::tesla, and the line
   * u(s) = b . P versus the arc length s gives the slope of the motion along B, so that p = p_T sqrt(1 + (du/ds)^2).
   * The sign of the charge is the one for which the centre of the circle is on the side of v x B, v the direction of
   * motion, assumed towards +w (downstream). Collinear points give q/p = 0. The position is the last point moved in a
   * straight line to z_seed, the slopes those of the direction there.
   *
   * @param p1, p2, p3 Points, upstream to downstream (increasing z)
   * @param frame      Bending frame
   * @param z_seed     Plane of the state [mm]
   * @param line_chi2  Output: chi2 of the line u(s), from the variances of b . P of the points
   * @return The state, direction +1, T = 0 and a zero covariance; std::nullopt if two points coincide in the bending
   *         plane, if the motion at the last point is not towards +w and +z, or if a point has no variance along B
   */
  std::optional<sand::tracker::kalman::state> circle_state(const station_point& p1, const station_point& p2,
                                                           const station_point& p3, const bending_frame& frame,
                                                           double z_seed, double& line_chi2);

  /**
   * @brief The triplets of a set of points ending on one point: the stations upstream of it within 2 + max_gap, at
   *        most max_gap stations skipped, with the cuts of cfg.
   *
   * @param points The points of the window, ordered by station
   * @param last   The downstream point of the triplets
   * @param used   Whether each point is already in a seed: those are skipped
   * @param frame  Bending frame
   * @param z_seed Plane of the state of the triplets: called with the most downstream wire plane of the groups of
   *               last, given by the caller as a function of the three points
   * @param cfg    Settings
   * @return The triplets, ordered by the stations of the first and second point (nearest first), then by points
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  std::vector<triplet> make_triplets(const std::vector<station_point>& points, std::size_t last,
                                     const std::vector<bool>& used, const bending_frame& frame,
                                     const std::function<double(const std::array<std::size_t, 3>&)>& z_seed,
                                     const triplet_config& cfg);

  /**
   * @brief Settings of the seed building: the configuration of the global sand::tracker::seeding::seed_builder.
   *
   * No defaults: every member comes from a key of the configuration, read by the builder. The reference value of each
   * key, its unit and its justification are in the Configuration section of sand::tracker::seeding::seed_builder.
   * Until set, a floating-point member is NaN, an integer one s_unset_int or s_unset_count and fit.start_offsets
   * empty, so that a key forgotten in the reading code fails check(); unique_points, a boolean, has no such value.
   */
  struct triplet_settings {
    point_config points;     ///< Keys points.max_chi2 and points.min_crossing
    triplet_config triplets; ///< Keys triplets.max_slope, triplets.max_line_chi2 and triplets.max_gap
    /// Key bending_frame.min_sin: least sine of the angle of the field with z, in (0, 1]
    double bending_min_sin{s_nan};
    /// Keys fit.max_iterations, fit.convergence, fit.prior_position, fit.prior_slope, fit.prior_qop,
    /// fit.start_offsets and fit.ambiguity_chi2
    fit_config fit;
    std::size_t min_wires{s_unset_count}; ///< Key min_wires: least number of wires of a seed, >= 7 (ndf >= 1)
    double max_chi2_ndf{s_nan};           ///< Key max_chi2_ndf: largest chi2 / ndf of seeding::seed_quality(), > 0
    double min_momentum{s_nan};           ///< Key min_momentum: least momentum of a seed [MeV], > 0
    double window_tolerance{s_nan};       ///< Key window_tolerance: largest time outside the window [ns], >= 0
    bool unique_points;                   ///< Key unique_points: a station point is in at most one seed
    double sigma_x{s_nan};                ///< Key covariance.sigma_x: standard deviation of x [mm], > 0
    double sigma_y{s_nan};                ///< Key covariance.sigma_y: standard deviation of y [mm], > 0
    double sigma_tx{s_nan};               ///< Key covariance.sigma_tx: standard deviation of tx, > 0
    double sigma_ty{s_nan};               ///< Key covariance.sigma_ty: standard deviation of ty, > 0
    double sigma_qop_relative{s_nan};     ///< Key covariance.sigma_qop_relative: scattering term of q/p, / |q/p|, > 0
    double sigma_qop_min{s_nan}; ///< Key covariance.sigma_qop_min: least standard deviation of q/p [1/MeV], > 0
  };

  /**
   * @brief Check the settings of the seed building: every member set, finite and in its range (the ranges of the
   *        Configuration section of sand::tracker::seeding::seed_builder).
   * @return The first problem, naming the key of the builder, or nothing if the settings are valid
   */
  std::optional<std::string> check(const triplet_settings& s);

  /// Counters of build_triplet_seeds(), summed over the calls that share them
  struct build_counters {
    /// Fitted triplets dropped because seeding::seed_quality() failed (a failure that depends on the data, such as a
    /// propagation of the fitted state to the plane of a wire that fails)
    std::size_t quality_failed{0};
  };

  /**
   * @brief The seeds of a set of hits of one time window: the algorithm of sand::tracker::seed_finder.
   *
   * The steps (docs/tracker/pattern_recognition.md, section "Seeds"): groups of adjacent wires, station points,
   * triplets from the most downstream station, the time fit of each triplet (seeding::fit_seed()), the quality of the
   * seed (seeding::seed_quality()) and its cuts, the selection of the best triplet per point and of the seeds of a
   * station by chi2 / ndf, and the covariance. The order and the values depend on the hits only: by station from
   * downstream, then by chi2 / ndf, then by point.
   *
   * @param hits     The `tracker_hits` store
   * @param keys     The hits to seed from: the hits of the window (sand::tracker::hits_per_window()), or a subset
   *                 (the free hits of the track finder), in any order
   * @param window   Index of the window, stored in the seeds
   * @param range    The window, for the time cut of the seeds
   * @param tracker  The tracker of sand::geoinfo
   * @param probe    Field probe, for the bending frame of each triplet
   * @param kfs      Session of the Kalman engine: propagation and calibration of the time fit and of seed_quality()
   * @param settings Settings
   * @param counters Incremented for each fitted triplet dropped because seeding::seed_quality() failed (logged with
   *                 UFW_DEBUG and its reason)
   * @return The seeds, with their chi2 and ndf from seeding::seed_quality(), whose status is ok for every seed
   * @pre settings passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws ufw::exception if the channel of a hit has no wire in the tracker
   */
  std::vector<seed> build_triplet_seeds(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                        std::size_t window, const reco::timerange& range,
                                        const sand::geoinfo::tracker_info& tracker, sand::field_probe& probe,
                                        sand::tracker::kalman::session& kfs, const triplet_settings& settings,
                                        build_counters& counters);

} // namespace sand::tracker::seeding::triplets
