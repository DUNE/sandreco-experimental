#pragma once

#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <optional>
#include <string>
#include <vector>

/**
 * @file daf.hpp
 * @brief Deterministic annealing filter (DAF) for the tracker: a track fit in which competing measurements (the two
 * sides of a wire, other digits on the same plane) enter with weights that are annealed from a high temperature down
 * to T = 1.
 *
 * Reference: R. Fruhwirth, A. Strandlie, Track fitting with ambiguities and noise: a study of elastic tracking and
 * nonlinear filters, Comput. Phys. Commun. 120 (1999) 197.
 *
 * See docs/kalman/daf.md.
 */

namespace sand::tracker::kalman {

  /// How the weights of the first pass are chosen.
  enum class daf_initial_weights {
    equal,      ///< 1/n for the n candidates of each site
    prediction, ///< From the prediction of the seed, propagated without updates, at the first temperature
  };

  /// Least number of measurements of a fit with one degree of freedom: one more than the parameters of the state
  inline constexpr unsigned int s_min_measurements = s_dim + 1;

  /// The value of daf_config::initial_weights that is not set: neither equal nor prediction
  inline constexpr daf_initial_weights s_unset_initial_weights = static_cast<daf_initial_weights>(-1);

  /**
   * @brief Settings of the deterministic annealing filter.
   *
   * No default values: every member comes from the configuration (key `daf` of the engine). The members start not
   * set (no temperature, NaN, s_unset_int, s_unset_initial_weights), which check() rejects; anneal_variance, a
   * boolean, has no value that is not set. Code that builds the struct directly sets every member.
   */
  struct daf_config {
    /// Annealing schedule, one pass per temperature. The first pass uses the initial weights, so the first
    /// temperature is repeated for a pass with weights computed from a track.
    std::vector<double> temperatures;
    double chi2_cut{sand::utils::s_nan}; ///< Cutoff chi2: a candidate with chi2 above it is suppressed (9: 3 sigma)
    int max_iterations{sand::utils::s_unset_int};     ///< Maximum number of extra passes at T = 1 after the schedule
    double convergence_threshold{sand::utils::s_nan}; ///< Converged when no weight changes by more than this in a pass
    double min_weight{sand::utils::s_nan}; ///< Candidates with a weight not above this are left out of the update
    bool anneal_variance{false};           ///< Measurement variance T V / w in the update (false: V / w)
    daf_initial_weights initial_weights{s_unset_initial_weights}; ///< Weights of the first pass
    /// Factor on the seed covariance in the final pass at T = 1 with the converged weights fixed, which gives the
    /// result; 1: no final pass, the result is the last pass of the annealing
    double final_prior_scale{sand::utils::s_nan};
  };

  /**
   * @brief Check a DAF configuration: the check of its owner, the engine, on its configuration.
   * @param cfg The configuration
   * @return The first problem, naming the key of the engine, or nothing if the configuration is valid: daf.temperatures
   *         not empty and all positive, daf.chi2_cut positive (infinite: no cutoff), daf.max_iterations not negative,
   *         daf.convergence_threshold positive, daf.min_weight in [0, 1), daf.initial_weights equal or prediction,
   *         daf.final_prior_scale at least 1. NaN and the values that are not set are problems.
   */
  std::optional<std::string> check(const daf_config& cfg);

  /// Outcome of daf_fit().
  enum class daf_status {
    ok,                    ///< The fit succeeded
    invalid_input,         ///< No sites, a site without candidates, sites not ordered, initial weights of the track
                           ///< not matching its candidates, ...
    propagation_failed,    ///< A propagation failed (track too steep, or stopped in the material along the motion)
    not_positive_definite, ///< A covariance matrix lost positive definiteness
    no_measurements,       ///< In a pass every candidate of every site had a weight below the minimum
  };

  /// What daf_fit() returns: the status and, on failure, an explanation.
  struct daf_outcome {
    daf_status status;  ///< What happened
    std::string reason; ///< Explanation of a failure (with the site and pass), empty on success

    /// Whether the fit succeeded; the result in track::fit is valid only then
    bool ok() const { return status == daf_status::ok; }
  };

  /**
   * @brief Fit a track with the deterministic annealing filter.
   * @param trk      The track: hypothesis and sites are the input, fit is overwritten with the result. The sites are
   *                 strictly monotonic in z, in the order given by dir: along the motion of the particle (z
   *                 increasing for a seed with direction +1, decreasing for direction -1), or against it (the
   *                 reverse). Precondition: the wires of the candidates of a site are on its plane (not checked: the
   *                 planes of sand::geoinfo, from which the sites are built, guarantee it).
   * @param seed     Seed (prior) with its covariance, on any plane; it is the starting point of every filter pass,
   *                 usually on the first site of the given order. Its direction (the sign of p_z) gives the direction
   *                 of motion, whatever the direction of the fit.
   * @param probe    Field probe, used by every propagation. Not const: a probe keeps lookup state.
   * @param material Material probe, used by every propagation. Not const: a probe may keep lookup state.
   * @param cal      Reconstruction calibration (drift and wire velocity, time resolution, offset)
   * @param prop_cfg Runge-Kutta settings
   * @param cfg      Annealing settings
   * @pre cal, prop_cfg and cfg pass their checks, check(const reco_calibration&), check(const propagator_config&) and
   *      check(const daf_config&): not checked here, their owner (the engine) checks them on its configuration
   * @param dir      Direction of the fit: whether the sites are given along the motion (the default) or against it.
   *                 It must match the order of the sites and the direction of the seed, otherwise the input is
   *                 invalid.
   * @return The outcome. If it is ok, trk.fit holds the smoothed states and the weights, in the order of the sites as
   *         given, and the direction of the fit; otherwise trk.fit is empty and the outcome has a status and a reason.
   *         Failures are reported in the outcome, not with exceptions.
   * @throws ufw::exception if the field probe or the material probe is unbound, as propagate()
   * @throws std::invalid_argument, before any propagation and whatever the material probe (also the empty probe of a
   *         session without material), if trk.hypothesis.mass is below s_min_heavy_particle_mass
   *         (check_energy_loss_hypothesis(): electrons and positrons until issue 174). An unsupported hypothesis is a
   *         usage error and not an outcome. abs_charge > 0 and mass >= 0 of the hypothesis are a precondition
   *         (particle_hypothesis), not checked.
   *
   * The particle hypothesis of the track (trk.hypothesis) enters every propagation: time of flight, energy loss and
   * multiple scattering.
   *
   * Multiple scattering uses the Highland formula with the logarithm on the radiation lengths T traversed by the
   * track (highland_theta0()). The fit computes T once, before the first pass, and the caller cannot give it: it is
   * approximated by sand::material_probe::radiation_lengths() along the straight line of the seed, with its slopes
   * and direction of motion, from the point of the line on the first site to the last site. It stores T in
   * trk.fit.traversed_radiation_lengths and uses it in every propagation of every pass. A fit along the motion and one
   * against it count the same layers between the same planes (the interval depends only on the direction of motion).
   *
   * For each temperature T of the schedule, one pass:
   *  - weights at T from the smoothed states of the previous pass (first pass: the initial weights, see below):
   *    chi2_i = r_i^2 / (T V)
   *    with r_i the residual of wire_time and V = time_resolution^2, phi_i = exp(-chi2_i / 2),
   *    w_i = phi_i / (sum_j phi_j + exp(-chi2_cut / (2T)));
   *  - filter: propagate site by site in the order of the sites (with material) and update with every candidate
   *    whose weight is above the minimum, sequentially, with variance T V / w (V / w if anneal_variance is false);
   *  - Rauch-Tung-Striebel smoother.
   *
   * After the schedule, passes at T = 1 are repeated until the weights computed from the last pass differ from those
   * it used by no more than convergence_threshold, or max_iterations extra passes are done.
   *
   * Then, unless final_prior_scale is 1, a final pass at T = 1 with those weights fixed and the covariance of the
   * seed multiplied by final_prior_scale gives the states, the residuals and chi2 of the result. In the
   * reconstruction the seed is built from the same digits as the fit, so it is not an independent measurement:
   * inflating its covariance removes its information, and chi2 has mean ndf = sum of the weights - 6.
   *
   * The first pass uses equal weights 1/n for the n candidates of each site, or, with initial_weights = prediction,
   * the weights at the first temperature from the seed propagated to each site without updates, with the variance
   * of the prediction added: r_i^2 / (T V + H C H^T). If the track has its own initial weights
   * (track::initial_weights not empty), the first pass uses them instead, whatever the configuration; they must have
   * one weight in [0, 1] per candidate, otherwise the input is invalid.
   *
   * In the first pass propagation and measurements are linearised at the predicted state (an extended Kalman
   * filter); in the following passes they are linearised around the smoothed track of the previous pass, while the
   * seed stays the same. With a single candidate per site, T = {1}, equal initial weights and weights that stay at 1,
   * the result is the plain filter and smoother.
   *
   * The candidates of a site are linearised at the same point, so the order in which they are applied does not
   * matter. A site where all the weights are below the minimum is crossed without update and listed in
   * skipped_sites; its weights are still recomputed after the pass.
   *
   * The time of the track is a parameter of the fit, nearly degenerate with the drift distances while the sides are
   * unknown: the seed must give the track time to a few ns. See docs/kalman/daf.md, section "Seed
   * requirements".
   *
   * Against the motion (dir = fit_direction::against_motion) the filter runs from the last site the particle crosses
   * to the first, and every propagation gains the energy that the particle lost (energy_loss_sign()): the q/p error
   * of the seed shrinks along the fit instead of growing, and the fit cannot stop in the material. It is meant for
   * tracks that stop in the tracker, which a fit along the motion loses when its momentum is slightly low. The
   * filter, the smoother and the result are otherwise the same: the state on the first site the particle crosses is
   * then the last of trk.fit.states, and the smoothed state there is the filtered one. See docs/kalman/daf.md,
   * section "Fit direction", for the choice of the direction.
   */
  daf_outcome daf_fit(track& trk, const state& seed, sand::field_probe& probe, sand::material_probe& material,
                      const reco_calibration& cal, const propagator_config& prop_cfg, const daf_config& cfg,
                      fit_direction dir = fit_direction::along_motion);

  /**
   * @brief DAF weights of the candidates of one site.
   * @param chi2        chi2 of each candidate
   * @param temperature Annealing temperature T
   * @param chi2_cut    Cutoff chi2
   * @return w_i = exp(-chi2_i / (2T)) / (sum_j exp(-chi2_j / (2T)) + exp(-chi2_cut / (2T))), computed with a common
   *         scale factor so that large chi2 values do not underflow to 0 / 0. A non-finite chi2 gets weight 0.
   */
  std::vector<double> daf_weights(const std::vector<double>& chi2, double temperature, double chi2_cut);

} // namespace sand::tracker::kalman
