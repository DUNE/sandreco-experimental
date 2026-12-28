#pragma once

#include "expected_measurement.hpp"

#include <tracker/state.h>

/**
 * @file update.hpp
 * @brief Kalman update of a state with one scalar measurement.
 *
 * The update uses the Joseph form of the covariance, which is much more robust under rounding than the short form
 * (I - K H) C, and symmetrises the result explicitly.
 */

namespace sand::tracker::kalman {

  /// A measured value and its variance.
  struct measurement {
    double value;    ///< Measured value
    double variance; ///< Its variance V, the square of its error
  };

  /**
   * @brief The state after one measurement.
   *
   * Gain K = C H^T / S with S = H C H^T + variance, covariance in Joseph form. See docs/kalman/measurement_update.md,
   * section "Gain K and update".
   *
   * @param in       State on the measurement plane
   * @param expected Expected value and its derivatives H, linearised at in
   * @param measured Measured value and variance. The annealing filter gives a measurement of weight w the variance
   *                 T V / w
   * @pre measured.variance > 0 and finite: a measurement without weight must be skipped, not given an infinite variance
   */
  state update(const state& in, const expected_measurement& expected, const measurement& measured);

  namespace detail {

    /**
     * @brief Symmetric part (C + C^T) / 2 of a general 6 x 6 matrix, as a symmetric matrix.
     *
     * update() and smooth() compute the new covariance as a general matrix_t and store it in a sym_matrix_t. SMatrix
     * does not allow assigning a general matrix to a symmetric one, so the copy has to be written element by element;
     * this helper is that copy. Taking (C + C^T) / 2, instead of one of the two triangles, also removes the small
     * asymmetries that rounding leaves in a product such as A C A^T. For a matrix that is already exactly symmetric
     * the result is the same matrix, bit for bit.
     *
     * See docs/kalman/measurement_update.md, section "Gain K and update", and docs/kalman/usage.md, section
     * "Public interface and namespace detail".
     * @param C General matrix, symmetric up to rounding
     * @return Symmetric matrix with elements (C(i, j) + C(j, i)) / 2
     */
    state::sym_matrix_t symmetrize(const state::matrix_t& C);

  } // namespace detail

} // namespace sand::tracker::kalman
