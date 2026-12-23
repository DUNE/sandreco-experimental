#pragma once

#include <common/utils/settings_checks.h>

#include <ufw/config.hpp>

#include <cstddef>
#include <limits>
#include <vector>

/**
 * @file statistics.hpp
 * @brief The statistics of a sample of values used by the summaries of the validation modules: the core mean and rms,
 *        the quantiles, the tail fractions, and the JSON summary of a sample.
 *
 * Library sand_tracker_validation_truth_comparison (src/data/tracker/validation), offered by the global
 * truth_comparison to the validation modules sand::tracker::tracker_validation and sand::tracker::seed_validation; the
 * definitions are those of docs/tracker/validation.md. Checked by the standalone test tracker_validation_library on
 * constructed cases.
 */

namespace sand::tracker::validation {

  // A quiet NaN (common/utils/settings_checks.h): the value of a statistic of an empty sample, and of a quantity that
  // cannot be computed
  using sand::utils::s_nan;

  /// Robust centre and width of a sample: mean and rms iterated within k rms (core()).
  struct core_statistics {
    double mean{s_nan};  ///< Core mean
    double sigma{s_nan}; ///< Core rms
    std::size_t n{0};    ///< Finite values of the sample
  };

  /// The width of the core of the summaries, in units of the rms of the previous iteration (docs/kalman/validation.md)
  inline constexpr double s_core_sigmas = 3.;
  /// The largest number of iterations of the core of the summaries (docs/kalman/validation.md)
  inline constexpr int s_core_iterations = 10;

  /**
   * @brief Core mean and rms of a sample, as in the studies of docs/kalman/validation.md.
   *
   * Start from the mean and rms of the finite values; then, up to iterations times, the mean and rms of the values
   * with |x - mean| < k rms, stopping early if fewer than two remain. Fewer than two finite values give NaN. The
   * summaries of the validation modules use k = s_core_sigmas and iterations = s_core_iterations.
   *
   * @param values     The sample, in any order; NaN and infinite values are left out
   * @param k          Half width of the core in rms
   * @param iterations Largest number of iterations
   * @return The core mean and rms and the number of finite values
   * @pre k > 0 and iterations >= 0: the callers pass s_core_sigmas and s_core_iterations
   */
  core_statistics core(const std::vector<double>& values, double k, int iterations);

  /**
   * @brief Quantile of the finite values of a sample, linearly interpolated between order statistics (the default
   *        of numpy.quantile): position p (n - 1) in the sorted values. NaN for an empty sample.
   *
   * TMath::Quantiles (type 7) and TMath::Median compute the same quantity but do not give the same bits (another
   * order of the operations of the interpolation), so this function is kept: the summaries stay identical.
   *
   * @param values The sample, in any order
   * @param p      Probability
   * @pre p in [0, 1]: the callers pass constants
   */
  double quantile(std::vector<double> values, double p);

  /**
   * @brief Fraction of the finite values with |x| > limit; NaN for a sample without finite values.
   * @param values The sample, in any order
   * @param limit  The limit
   * @pre limit >= 0
   */
  double tail_fraction(const std::vector<double>& values, double limit);

  /// The values the tail of sample_summary() is counted on
  enum class tail_scale {
    values,     ///< The values themselves: |x| > 3 (pulls; every quantity of the seed validation)
    core_sigmas ///< The values in units of the core: |x - core mean| / core sigma > 3, NaN if core sigma <= 0
  };

  /**
   * @brief The statistics of a sample in a summary: "n" (finite values), "core_mean" and "core_sigma" (core() with
   *        s_core_sigmas and s_core_iterations), "median", "half_width_68" (half the distance between the quantiles
   *        0.16 and 0.84, the central 68%, one sigma of a Gaussian) and "tail_3" (tail_fraction() beyond 3 of the
   *        values or of the values in units of the core, as tail says).
   *
   * The track validation counts the tail of the pulls on the values and that of dp/p and of the residuals in units of
   * the core; the seed validation counts every tail on the values (docs/tracker/validation.md).
   *
   * @param values The sample, in any order
   * @param tail   What the tail is counted on
   * @return A JSON object with the six keys; NaN where a statistic cannot be computed (nan_to_null() writes them)
   */
  ufw::json sample_summary(const std::vector<double>& values, tail_scale tail);

} // namespace sand::tracker::validation
