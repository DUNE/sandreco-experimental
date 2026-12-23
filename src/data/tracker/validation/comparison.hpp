#pragma once

#include <mc_truth/mc_truth.hpp>
#include <validation/statistics.hpp>

#include <tracker/seed.h>
#include <tracker/track.h>

#include <array>

/**
 * @file comparison.hpp
 * @brief The comparison of a fitted state, a seed or a hypothesis summary with the true state of the particle on the
 *        same plane (residuals, pulls, dp/p, charge), and of the side chosen by the fit with the true side of a wire.
 *
 * Library sand_tracker_validation_truth_comparison (src/data/tracker/validation), offered by the global
 * truth_comparison to the validation modules sand::tracker::tracker_validation and sand::tracker::seed_validation; the
 * definitions are those of docs/tracker/validation.md. Checked by the standalone test tracker_validation_library on
 * constructed cases.
 * For validation only: these functions read the Monte Carlo truth (sand_tracker_mc_truth), and no reconstruction
 * component may use them (ctest mc_truth_boundary).
 */

namespace sand::tracker::validation {

  /// A reconstructed state (a fitted site, a seed, or the q/p of a hypothesis summary) against the true state of the
  /// particle on the same plane: compare_state(), compare_seed(), compare_hypothesis().
  struct state_comparison {
    double dp_over_p{s_nan}; ///< (p_reco - p_true) / p_true, p_reco = |charge| / |q/p|
    /// residuals / sqrt(C_kk), with the stored covariance; NaN where the variance is not positive
    std::array<double, sand::tracker::track::state_size> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// Reconstructed minus true, in the order of sand::tracker::track::state_index: x, y [mm], tx, ty, q/p [1/MeV],
    /// t [ns]
    std::array<double, sand::tracker::track::state_size> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// The sign of the reconstructed q/p is that of the true q/p (false for q/p = 0); set by compare_state() and
    /// compare_seed()
    bool charge_correct{false};
  };

  /**
   * @brief Compare a fitted site with the true state on its plane.
   *
   * p_fit = |charge| / |q/p| of the site; the residual of parameter k is fit_k - true_k and its pull the residual over
   * sqrt(C_kk), with the stored covariance, in the order of sand::tracker::track::state_index (x, y, tx, ty, q/p, t).
   * A pull is NaN if its variance is not positive. charge_correct: the signs of the q/p of the site and of the true
   * q/p agree.
   *
   * @param s      The fitted site
   * @param truth  The true state of the particle on the plane of the site
   * @param charge Charge of the particle [e]
   */
  state_comparison compare_state(const sand::tracker::track::site& s,
                                 const sand::tracker::mc_truth::plane_crossing& truth, double charge);

  /**
   * @brief Compare a seed with the true state on its plane: as compare_state(), with the covariance of the seed, and
   *        p_seed = +inf for q/p = 0 (a straight seed), whatever the charge.
   * @param s      The seed
   * @param truth  The true state of the particle on the plane of the seed
   * @param charge Charge of the particle [e]
   */
  state_comparison compare_seed(const sand::tracker::seed& s, const sand::tracker::mc_truth::plane_crossing& truth,
                                double charge);

  /**
   * @brief Comparison of the q/p of a hypothesis summary with the truth.
   * @param h      The summary: q/p and its standard deviation on the first site along the motion
   * @param truth  True state of the particle on that plane
   * @param charge Charge of the particle [e]
   * @return dp_over_p from |charge| / |h.qop| and the pull of q/p, (h.qop - q/p_true) / h.qop_sigma, at position QOP;
   *         the other pulls are NaN
   */
  state_comparison compare_hypothesis(const sand::tracker::track::hypothesis_fit& h,
                                      const sand::tracker::mc_truth::plane_crossing& truth, double charge);

  /**
   * @brief Of the two candidates of a digit (its two sides), whether the one with the larger DAF weight is on the true
   *        side (kalman::wire_side() of the true state). Equal weights are not a choice: false.
   * @param a, b      The two candidates of one digit, one per side
   * @param true_side The side of the true state at the wire, +1 or -1
   */
  bool side_correct(const sand::tracker::track::hit_on_track& a, const sand::tracker::track::hit_on_track& b,
                    int true_side);

} // namespace sand::tracker::validation
