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
 * See docs/kalman/daf.md, and docs/kalman/usage.md, section "Engine and session".
 */

namespace sand::tracker::kalman {

  /// One competing measurement on a site: a wire, its TDC and a left-right hypothesis.
  struct measurement_candidate {
    wire_geometry wire; ///< The wire; precondition: its plane is that of the site (not checked)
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
   * @brief Order of the sites of a track with respect to the motion of the particle, which is the direction of the
   * fit: the filter runs through the sites in the order given.
   *
   * The motion itself is the direction of the seed (state::direction, the sign of p_z), as for propagate(). Along the
   * motion the propagation from site to site loses energy; against it, it gains energy (energy_loss_sign()). The
   * direction is declared by the caller and checked against the order of the sites, never inferred from it.
   *
   * See docs/kalman/daf.md, section "Fit direction".
   */
  enum class fit_direction {
    along_motion,   ///< Sites in the order of the motion; the seed is usually on the first site the particle crosses
    against_motion, ///< Sites in the reverse order; the seed is usually on the last site the particle crosses
  };

  /**
   * @brief Result of the fit of a track by daf_fit().
   *
   * The vectors follow the order of track::sites as given to the fit, whatever the direction, and, inside a site, the
   * order of its candidates. In a fit against the motion the first site the particle crosses is the last one:
   * states.back(). With the final pass (daf_config::final_prior_scale != 1), states, residuals, skipped_sites, chi2
   * and smoothed_chi2 come from it, and weights are the converged weights it used.
   */
  struct daf_result {
    /// Direction of the fit that gave the result: the order of the sites, and so of the vectors below, with respect
    /// to the motion
    fit_direction direction{fit_direction::along_motion};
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
    /// Radiation lengths T traversed by the track, for the logarithm of the Highland formula, the same in every
    /// pass: approximated by sand::material_probe::radiation_lengths() along the straight line of the seed from the
    /// first to the last site (zero without material)
    double traversed_radiation_lengths{0};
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
   * hypothesis and sites, set by the caller before the fit, and optionally initial_weights. The particle hypothesis belongs to the track, not to the
   * session: the same session fits tracks with different hypotheses. It is used by every propagation of the fit (time
   * of flight, energy loss, multiple scattering). The sites are ordered along the motion of the particle, or against
   * it for a fit against the motion (fit_direction), strictly in z.
   *
   * \par Result
   * fit, written by daf_fit() (or session::fit()), which overwrites it at each call. It is valid only if the outcome
   * returned by the fit is ok (daf_outcome::ok()); after a failure it is empty (a value-initialised daf_result).
   *
   * No default values for the hypothesis, as for particle_hypothesis: code that builds a track sets it.
   *
   * See docs/kalman/usage.md, section "Engine and session", paragraph "Track".
   */
  struct track {
    particle_hypothesis hypothesis; ///< Input: particle hypothesis (mass and |q|)
    std::vector<site> sites;        ///< Input: sites ordered along (or, fitting against it, against) the motion
    daf_result fit;                 ///< Result of the last fit, valid only if its outcome is ok
    /**
     * Input, optional: weights of the first pass of the fit, initial_weights[k][i] for candidate i of site k, each in
     * [0, 1]. Empty (the default): the first pass uses the initial weights of the configuration
     * (daf_config::initial_weights). Not empty: they replace them, for example the weights of a previous fit of the
     * same track, to refit it (see docs/kalman/daf.md, section "Initial weights"). Not changed by the fit.
     */
    std::vector<std::vector<double>> initial_weights;
  };

} // namespace sand::tracker::kalman
