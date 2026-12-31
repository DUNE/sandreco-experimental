#pragma once

#include <mc_truth/mc_truth.hpp>
#include <validation/statistics.hpp>

#include <tracker/state.h>

#include <array>

/**
 * @file comparison.hpp
 * @brief The comparison of a reconstructed state, of a track or of a seed, with the true state of the particle on the
 *        same plane: residuals, pulls, dp/p, charge.
 *
 * Library sand_tracker_validation_truth_comparison (src/data/tracker/validation), offered by the global
 * truth_comparison to the validation modules sand::tracker::track_validation and sand::tracker::seed_validation; the
 * definitions are those of docs/tracker/validation.md. Checked by the standalone test validation_truth_comparison on
 * constructed cases.
 * For validation only: these functions read the Monte Carlo truth (sand_tracker_mc_truth), and no reconstruction
 * component may use them (ctest mc_truth_boundary).
 */

namespace sand::tracker::validation {

  /// A reconstructed state against the true state of the particle on the same plane: compare_state()
  struct state_comparison {
    double dp_over_p{s_nan}; ///< (p_reco - p_true) / p_true, p_reco = |charge| / |q/p|
    /// residuals / sqrt(C_kk), with the stored covariance; NaN where the variance is not positive
    std::array<double, state::s_dim> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// Reconstructed minus true, in the order of sand::tracker::state::component: x, y [mm], tx, ty, q/p [1/MeV],
    /// t [ns]
    std::array<double, state::s_dim> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// The sign of the reconstructed q/p is that of the true q/p (false for q/p = 0)
    bool charge_correct{false};
  };

  /**
   * @brief Compare a reconstructed state with the true one on its plane.
   *
   * p_reco = |charge| / |q/p|, infinite for a straight state (q/p = 0). A pull is the residual over sqrt(C_kk), NaN if
   * the variance C_kk is not positive.
   *
   * @param reco   The reconstructed state
   * @param truth  The true state of the particle on the same plane
   * @param charge Charge of the particle [e]
   */
  state_comparison compare_state(const state& reco, const mc_truth::plane_crossing& truth, double charge);

} // namespace sand::tracker::validation
