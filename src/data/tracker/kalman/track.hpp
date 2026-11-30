#pragma once

#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/state.hpp>

#include <cstddef>
#include <vector>

/**
 * @file track.hpp
 * @brief The track that the core of the Kalman library fits: particle hypothesis, sites with competing candidates,
 * and the fit result.
 *
 * See docs/kalman_filter.md, sections "2.11 Deterministic annealing filter" and "3.1 Engine and session".
 */

namespace sand::tracker::kalman {

  /// One competing measurement on a site: a wire, its TDC and a left-right hypothesis.
  struct measurement_candidate {
    wire_geometry wire; ///< The wire; its plane must be the plane of the site
    double tdc{0};      ///< Measured TDC time [ns]
    int side{+1};       ///< Left-right hypothesis: +1 or -1, the sign of the distance of closest approach
    std::size_t id{0};  ///< Opaque identifier, not used by the fit (for example the index of the digit)
  };

  /**
   * @brief The candidates on one wire plane.
   *
   * A wire digit gives two candidates, one per side; other digits on the same plane are more candidates. At most
   * one candidate is expected to belong to the track; the deterministic annealing filter decides which by the
   * weights.
   */
  struct site {
    double z{0};                                   ///< Plane [mm]
    std::vector<measurement_candidate> candidates; ///< Competing measurements, at least one
  };

  /**
   * @brief Result of the fit of a track by daf_fit().
   *
   * The vectors follow the order of track::sites and, inside a site, the order of its candidates. With the final pass
   * (daf_config::final_prior_scale != 1), states, residuals, skipped_sites, chi2 and smoothed_chi2 come from it, and
   * weights are the converged weights it used.
   */
  struct daf_result {
    std::vector<state> states;                ///< Smoothed state on each site
    std::vector<std::vector<double>> weights; ///< weights[k][i]: weight of candidate i of site k
    /// residuals[k][i]: measured minus predicted TDC of candidate i of site k on the smoothed state [ns]
    std::vector<std::vector<double>> residuals;
    std::vector<std::size_t> skipped_sites; ///< Sites with no candidate above the minimum weight in the last pass
    /// Filter chi2 of the last forward pass: sum over the candidates used of w_i r_i^2 / (V + H C H^T), with r_i the
    /// residual before the update and C the covariance before it (V unscaled by the temperature)
    double chi2{0};
    /// Sum over all candidates of w_i r_i^2 / V with the smoothed residuals; lower than chi2, since the smoothed track
    /// follows part of the scattering
    double smoothed_chi2{0};
    double ndf{0};         ///< Sum of all the weights minus 6, the number of track parameters
    int iterations{0};     ///< Number of passes (filter and smoother) done, the final pass included
    bool converged{false}; ///< Whether the last pass changed no weight by more than the threshold
  };

  /**
   * @brief A track as the core of the Kalman library fits it: particle hypothesis, sites, and the fit result.
   *
   * Internal to the Kalman library: it is not ufw data and does not pass between modules. The reconstruction module
   * that fits converts it to its own output type.
   *
   * \par Input
   * hypothesis and sites, set by the caller before the fit. The particle hypothesis belongs to the track, not to the
   * session: the same session fits tracks with different hypotheses. It is used by every propagation of the fit (time
   * of flight, energy loss, multiple scattering). The sites are ordered along the motion of the particle.
   *
   * \par Result
   * fit, written by daf_fit() (or session::fit()), which overwrites it at each call. It is valid only if the outcome
   * returned by the fit is ok (daf_outcome::ok()); after a failure it is empty (a value-initialised daf_result).
   *
   * No default values for the hypothesis, as for particle_hypothesis: code that builds a track sets it.
   *
   * See docs/kalman_filter.md, section "3.1 Engine and session", paragraph "Track".
   */
  struct track {
    particle_hypothesis hypothesis; ///< Input: particle hypothesis (mass and |q|)
    std::vector<site> sites;        ///< Input: sites ordered along the motion of the particle
    daf_result fit;                 ///< Result of the last fit, valid only if its outcome is ok
  };

} // namespace sand::tracker::kalman
