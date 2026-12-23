#pragma once

#include <kalman_engine/kalman/session.hpp>
#include <kalman_engine/kalman/state.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>

#include <common/sand.h>
#include <common/utils/settings_checks.h>

#include <optional>
#include <string>
#include <vector>

/**
 * @file seed_time_fit.hpp
 * @brief The fit of the TDC of the wires of a seed, with the measurement model of the Kalman fit, that refines its
 *        state and gives its time, and its settings. Nothing here depends on triplets of stations: the fit starts
 *        from any state on the seed plane. One of the seeding utilities (seeding/utilities/). Nothing here
 * reads sand::geoinfo or the Monte Carlo truth: the seeder gives the place of each wire. Checked on constructed wires by
 * the standalone test tracker_seeding_utilities. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  // A quiet NaN, and the values of a setting that is not set (common/utils/settings_checks.h)
  using sand::utils::s_nan;
  using sand::utils::s_unset_count;
  using sand::utils::s_unset_int;

  /// Settings of the fit of the TDC of the wires of a seed (keys `fit.*` of sand::tracker::seeding::seed_builder); NaN,
  /// s_unset_int or empty until set.
  struct fit_config {
    int max_iterations{s_unset_int}; ///< Largest number of Gauss-Newton iterations, >= 1
    double convergence{s_nan};       ///< The fit stops when the time changes by less [ns], > 0
    double prior_position{s_nan};    ///< Standard deviation of the prior on x and y of the initial state [mm], > 0
    double prior_slope{s_nan};       ///< Standard deviation of the prior on tx and ty [1], > 0
    double prior_qop{s_nan};         ///< Standard deviation of the prior on q/p [1/MeV], > 0
    /// Offsets of the starting points of the fit along the bending coordinate [mm], the first usually 0: each start
    /// gives the fit other sides of the wires to begin with; the fit of smallest chi2 is kept. Not empty: an empty
    /// list is the value of the setting not set
    std::vector<double> start_offsets;
    /// A fit from another start whose chi2 exceeds the smallest by at most this is an ambiguity: its time difference
    /// is reported in fit_result::ambiguity, >= 0
    double ambiguity_chi2{s_nan};
  };

  /**
   * @brief Check the settings of the fit of a seed.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid
   */
  std::optional<std::string> check(const fit_config& cfg);

  /// Result of fit_seed().
  struct fit_result {
    bool ok{false};                     ///< The fit converged; the other members are valid only then
    std::string reason;                 ///< Why the fit failed
    sand::tracker::kalman::state state; ///< Fitted state on the seed plane, with the covariance of the fit
    double chi2{s_nan};                 ///< chi2 of the TDC
    int ndf{0};                         ///< Number of wires minus 6
    std::vector<int> sides;             ///< Per wire, the side of the track (sign of the distance of closest approach)
    int iterations{0};                  ///< Iterations done
    int converged{0};                   ///< Number of starts whose fit converged
    /// Largest |t difference| between this fit and a fit from another start with a chi2 at most ambiguity_chi2
    /// larger: the left-right ambiguity of the time [ns]; 0 without such a fit
    double ambiguity{0.};
  };

  /**
   * @brief Fit the state of a seed to the TDC of its wires, with the measurement model of the Kalman fit.
   *
   * For a crossing time t on the seed plane, the expected TDC of a wire is the one of
   * sand::tracker::kalman::wire_time() on the state propagated to the plane of the wire, at beta = 1 (a massless
   * particle hypothesis: the time of flight along the seed is its length over c):
   *
   *     TDC = t - tof + L / v_w + |d| / v_d + t0_offset
   *
   * with the side of each wire the sign of its distance d. Solved for t, each wire gives its time
   * t_i = TDC_i - (prediction at t = 0); their mean is the time of the seed for a fixed geometry. The positions of the
   * station points are known to a few millimetres only, which is 20 ns per millimetre of drift distance: the state
   * and the time are therefore fitted together, by Gauss-Newton iterations on the six parameters, with the sides
   * updated at each iteration and a weak prior on the initial state (none on t). The first time of each start is the
   * median of its t_i.
   *
   * The time is degenerate with a shift of the track across the wires when the track passes all its wires on the same
   * side, and the chi2 can have several minima, one per pattern of sides. The fit is therefore started from the
   * initial state moved by each of cfg.start_offsets along shift, and the fit of smallest chi2 is kept; the largest
   * time difference with a fit whose chi2 is at most cfg.ambiguity_chi2 larger is reported as its ambiguity.
   *
   * @param initial The initial state on the seed plane, from the seeder (the circle of a triplet,
   *                triplets::detail::circle_state()); its T is not used
   * @param wires   The hits of the seed, one per wire
   * @param kfs     Session of the Kalman engine: field-only propagation (session::propagate_in_field(), hypothesis
   *                s_seed_time_hypothesis of seed_fit_interface.hpp) and the calibration (velocities, offset, and the
   *                time resolution, the error of a TDC)
   * @param cfg     Settings
   * @param shift   Unit vector of the starting offsets, in the xy plane (its z is not used): the bending coordinate,
   *                across the wires
   * @return The fit, with the covariance of the parameters, the inverse of the normal matrix at the fitted state; not
   *         ok if the fits from all the starts failed (a propagation fails, the normal matrix cannot be inverted, no
   *         convergence in cfg.max_iterations), with the reason of the first
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  fit_result fit_seed(const sand::tracker::kalman::state& initial,
                      const std::vector<sand::tracker::kalman::located_hit>& wires, sand::tracker::kalman::session& kfs,
                      const fit_config& cfg, const sand::dir_3d& shift);

} // namespace sand::tracker::seeding
