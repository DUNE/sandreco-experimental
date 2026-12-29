#pragma once

#include <tracker/state.h>

#include <optional>
#include <vector>

/**
 * @file smoother.hpp
 * @brief Rauch-Tung-Striebel smoother. See docs/kalman/measurement_update.md, section "Smoother".
 */

namespace sand::tracker::kalman {

  /**
   * @brief One step of a forward filter pass, kept for the smoother.
   *
   * The smoother needs, at each plane k + 1, the predicted state x_{k+1|k} with its covariance, the filtered state
   * x_{k+1|k+1}, and the transport Jacobian F_{k+1} from plane k to plane k + 1. See docs/kalman/measurement_update.md,
   * section "Smoother".
   */
  struct filter_step {
    state predicted;   ///< Before the update at this plane
    state filtered;    ///< After the update at this plane
    state::matrix_t F; ///< Transport from the previous filtered state to this plane
  };

  /**
   * @brief Rauch-Tung-Striebel smoother.
   *
   * Smoother gain G_k = C_{k|k} F_{k+1}^T (C_{k+1|k})^-1, then x_{k|N} and C_{k|N} backwards from the last plane N.
   * See docs/kalman/measurement_update.md, section "Smoother".
   *
   * @param steps Forward filter steps in the order they were filtered; steps[0].F is not used.
   * @return Smoothed states, one per step, or nothing if a predicted covariance cannot be inverted.
   */
  std::optional<std::vector<state>> smooth(const std::vector<filter_step>& steps);

} // namespace sand::tracker::kalman
