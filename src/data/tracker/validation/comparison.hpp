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
 * Library sand_tracker_validation (src/data/tracker/validation), used by the validation modules
 * sand::tracker::tracker_validation and sand::tracker::seed_validation; the definitions are those of
 * docs/tracker/validation.md. Checked by the standalone test tracker_validation_library on constructed cases.
 * For validation only: these functions read the Monte Carlo truth (sand_tracker_mc_truth), and no reconstruction
 * component may use them (ctest mc_truth_boundary).
 */

namespace sand::tracker::validation {

  /// The state of a fitted site against the true state of the particle on the same plane.
  struct state_comparison {
    double dp_over_p{s_nan}; ///< (p_fit - p_true) / p_true
    std::array<double, sand::tracker::track::state_size> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan}; ///< Pulls
    /// Fit minus true, in the order of sand::tracker::track::state_index: x, y [mm], tx, ty, q/p [1/MeV], t [ns]
    std::array<double, sand::tracker::track::state_size> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
  };

  /**
   * @brief Compare a fitted site with the true state on its plane.
   *
   * p_fit = |charge| / |q/p| of the site; the residual of parameter k is fit_k - true_k and its pull the residual over
   * sqrt(C_kk), with the stored covariance, in the order of sand::tracker::track::state_index (x, y, tx, ty, q/p, t).
   * A pull is NaN if its variance is not positive.
   *
   * @param s      The fitted site
   * @param truth  The true state of the particle on the plane of the site
   * @param charge Charge of the particle [e]
   */
  state_comparison compare_state(const sand::tracker::track::site& s,
                                 const sand::tracker::mc_truth::plane_crossing& truth, double charge);

  /// The state of a seed against the true state of the particle on the seed plane.
  struct seed_comparison {
    /// Seed minus true, in the order of sand::tracker::track::state_index: x, y [mm], tx, ty, q/p [1/MeV], t [ns]
    std::array<double, sand::tracker::track::state_size> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// residuals / sqrt(C_kk), with the covariance of the seed; NaN where the variance is not positive
    std::array<double, sand::tracker::track::state_size> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    double dp_over_p{s_nan};    ///< (p_seed - p_true) / p_true, p_seed = |charge| / |q/p|; +inf for q/p = 0
    bool charge_correct{false}; ///< The sign of the q/p of the seed is that of the true q/p (false for q/p = 0)
  };

  /**
   * @brief Compare a seed with the true state on its plane.
   * @param s      The seed
   * @param truth  The true state of the particle on the plane of the seed
   * @param charge Charge of the particle [e]
   */
  seed_comparison compare_seed(const sand::tracker::seed& s, const sand::tracker::mc_truth::plane_crossing& truth,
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
