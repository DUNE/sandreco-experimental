#include "daf.hpp"
#include "smoother.hpp"

#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/material_step.hpp>
#include <tracker_kalman/update.hpp>

#include <Math/CholeskyDecomp.h>

#include <fmt/format.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <utility>

namespace sand::tracker::kalman {

  namespace {

    /// Whether a symmetric matrix is positive definite: all its elements finite, and its Cholesky decomposition by ROOT
    /// succeeds. The finiteness is checked first: CholeskyDecomp rejects a pivot only when it is <= 0, so a NaN would
    /// pass it.
    bool positive_definite(const state::sym_matrix_t& c) {
      return std::all_of(c.begin(), c.end(), [](double x) { return std::isfinite(x); })
          && ROOT::Math::CholeskyDecomp<double, state::s_dim>(c).ok();
    }

    /// Fixed inputs of a fit, shared by all passes.
    struct fit_inputs {
      const state& initial;
      const std::vector<site>& sites;
      const sand::particle& particle;
      /// Radiation lengths traversed by the track, for the logarithm of the Highland formula: the same in every
      /// propagation; set only in daf_fit(), from sand::material_model::radiation_lengths() along the seed line
      double radiation_lengths;
      const propagation_setup& propagation;
      const daf_config& settings;
    };

    /// Variance V of the measured time of a candidate, that of its wire
    double tdc_variance(const measurement_candidate& candidate) {
      return candidate.calibration.time_resolution * candidate.calibration.time_resolution;
    }

    expected_measurement expected_tdc(const state& s, const measurement_candidate& candidate) {
      return kalman::expected_tdc(s, *candidate.wire, candidate.side, candidate.calibration);
    }

    /// Output of one pass of filter and smoother.
    struct pass_output {
      daf_status status{daf_status::ok};
      std::string reason;
      std::vector<state> smoothed;
      std::vector<std::size_t> skipped;
      double filter_chi2{0}; ///< Sum of w r_pred^2 / (V + H C H^T) over the candidates used
    };

    pass_output pass_failure(daf_status s, std::string reason) {
      pass_output out;
      out.status = s;
      out.reason = std::move(reason);
      return out;
    }

    /**
     * One filter pass, in the order of the sites, at temperature T with the given weights, followed by the smoother.
     * The variance of a measurement in the update is T V / w with annealing of the variance, V / w without. Without a
     * reference the propagation and the measurements are linearised along the pass itself (extended Kalman filter);
     * with a reference (the smoothed states of the previous pass) they are linearised around it.
     */
    pass_output run_pass(const fit_inputs& in, const std::vector<std::vector<double>>& weights,
                         const std::vector<state>* reference, double temperature) {
      auto const& sites            = in.sites;
      double const variance_factor = in.settings.anneal_variance ? temperature : 1.;
      state current                = in.initial; // filtered state on the previous plane
      state::vector_t current_ref{};             // reference parameters on the previous plane
      if (reference) {
        if (in.initial.z == sites.front().z) {
          current_ref = reference->front().par;
        } else {
          auto const back =
              propagate_to_plane(reference->front(), in.initial.z, in.particle, in.radiation_lengths, in.propagation);
          if (!back) {
            return pass_failure(daf_status::propagation_failed,
                                "propagation of the reference from the first site to the initial plane failed");
          }
          current_ref = back->state.par;
        }
      }

      pass_output out;
      std::vector<filter_step> steps;
      steps.reserve(sites.size());
      for (std::size_t k = 0; k < sites.size(); ++k) {
        state base = current;
        if (reference) {
          base.par = current_ref;
        }
        auto const propagated = propagate_to_plane(base, sites[k].z, in.particle, in.radiation_lengths, in.propagation);
        if (!propagated) {
          return pass_failure(daf_status::propagation_failed, "propagation to site " + std::to_string(k) + " failed");
        }
        state predicted = propagated->state;
        if (reference) {
          predicted.par = propagated->state.par + propagated->jacobian * (current.par - current_ref);
        }

        // All the candidates of the site are linearised at the same point.
        state lin = predicted;
        if (reference) {
          lin.par = (*reference)[k].par;
        }
        state filtered = predicted;
        bool used      = false;
        for (std::size_t i = 0; i < sites[k].candidates.size(); ++i) {
          double const w = weights[k][i];
          if (!(w > in.settings.min_weight)) {
            continue;
          }
          auto const& candidate = sites[k].candidates[i];
          auto expected         = expected_tdc(lin, candidate);
          expected.value += ROOT::Math::Dot(expected.derivatives, filtered.par - lin.par);
          double const variance = tdc_variance(candidate);
          double const residual = candidate.tdc - expected.value;
          double const hch      = ROOT::Math::Dot(expected.derivatives, filtered.cov * expected.derivatives);
          out.filter_chi2 += w * residual * residual / (variance + hch);
          filtered = update(filtered, expected, {candidate.tdc, variance_factor * variance / w});
          used     = true;
        }
        if (!used) {
          out.skipped.push_back(k);
        }
        if (!positive_definite(filtered.cov)) {
          return pass_failure(daf_status::not_positive_definite,
                              "filtered covariance on site " + std::to_string(k) + " is not positive definite");
        }
        steps.push_back({predicted, filtered, propagated->jacobian});
        current = filtered;
        if (reference) {
          current_ref = (*reference)[k].par;
        }
      }
      if (out.skipped.size() == sites.size()) {
        return pass_failure(daf_status::no_measurements, "no candidate above the minimum weight on any site");
      }

      auto smoothed = smooth(steps);
      if (!smoothed) {
        return pass_failure(daf_status::not_positive_definite,
                            "a predicted covariance could not be inverted in the smoother");
      }
      for (std::size_t k = 0; k < smoothed->size(); ++k) {
        if (!positive_definite((*smoothed)[k].cov)) {
          return pass_failure(daf_status::not_positive_definite,
                              "smoothed covariance on site " + std::to_string(k) + " is not positive definite");
        }
      }
      out.smoothed = std::move(*smoothed);
      return out;
    }

    /// Residual (measured minus predicted TDC) of every candidate on the smoothed states.
    std::vector<std::vector<double>> candidate_residuals(const fit_inputs& in, const std::vector<state>& smoothed) {
      std::vector<std::vector<double>> r(in.sites.size());
      for (std::size_t k = 0; k < in.sites.size(); ++k) {
        for (auto const& c : in.sites[k].candidates) {
          r[k].push_back(c.tdc - expected_tdc(smoothed[k], c).value);
        }
      }
      return r;
    }

    /// DAF weights at temperature T from the residuals on the smoothed states.
    std::vector<std::vector<double>> weights_from_residuals(const fit_inputs& in,
                                                            const std::vector<std::vector<double>>& residuals,
                                                            double temperature) {
      std::vector<std::vector<double>> w(residuals.size());
      for (std::size_t k = 0; k < residuals.size(); ++k) {
        std::vector<double> chi2;
        for (std::size_t i = 0; i < residuals[k].size(); ++i) {
          chi2.push_back(residuals[k][i] * residuals[k][i] / tdc_variance(in.sites[k].candidates[i]));
        }
        w[k] = daf_weights(chi2, temperature, in.settings.chi2_cut);
      }
      return w;
    }

    /// Largest absolute difference between two sets of weights.
    double weight_change(const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& b) {
      double change = 0.;
      for (std::size_t k = 0; k < a.size(); ++k) {
        for (std::size_t i = 0; i < a[k].size(); ++i) {
          change = std::max(change, std::abs(a[k][i] - b[k][i]));
        }
      }
      return change;
    }

    /**
     * First-pass weights from the prediction of the seed, propagated without updates, at temperature T: the weight
     * formula with r^2 / (T V + H C H^T) in place of r^2 / (T V), C the covariance of the prediction.
     */
    pass_output prediction_weights(const fit_inputs& in, double temperature,
                                   std::vector<std::vector<double>>& weights) {
      state current = in.initial;
      for (std::size_t k = 0; k < in.sites.size(); ++k) {
        auto const propagated =
            propagate_to_plane(current, in.sites[k].z, in.particle, in.radiation_lengths, in.propagation);
        if (!propagated) {
          return pass_failure(daf_status::propagation_failed,
                              "propagation of the seed to site " + std::to_string(k) + " failed");
        }
        current = propagated->state;
        std::vector<double> chi2;
        for (auto const& c : in.sites[k].candidates) {
          auto const expected   = expected_tdc(current, c);
          double const residual = c.tdc - expected.value;
          double const hch      = ROOT::Math::Dot(expected.derivatives, current.cov * expected.derivatives);
          // daf_weights divides by 2T: this gives exp(-r^2 / (2 (T V + H C H^T))).
          chi2.push_back(temperature * residual * residual / (temperature * tdc_variance(c) + hch));
        }
        weights[k] = daf_weights(chi2, temperature, in.settings.chi2_cut);
      }
      return {};
    }

    /**
     * Explanation of the first problem in the input, if any. The sites must be strictly monotonic in z, increasing
     * along the propagation of the fit: z * order increasing, with order = the direction of the seed (the sign of
     * p_z) along the motion, its opposite against it.
     */
    std::optional<std::string> check_input(const state& initial, const track& trk, fit_direction dir) {
      if (dir != fit_direction::along_motion && dir != fit_direction::against_motion) {
        return "the direction of the fit must be along_motion or against_motion";
      }
      bool const along  = dir == fit_direction::along_motion;
      int const order   = along ? sign(initial.motion) : -sign(initial.motion); // sign of z from a site to the next
      auto const& sites = trk.sites;
      if (sites.empty()) {
        return "no sites";
      }
      for (std::size_t k = 0; k < sites.size(); ++k) {
        auto const& s = sites[k];
        if (s.candidates.empty()) {
          return "site " + std::to_string(k) + " has no candidates";
        }
        for (auto const& c : s.candidates) {
          if (c.side != +1 && c.side != -1) {
            return "a candidate of site " + std::to_string(k) + " has side " + std::to_string(c.side)
                 + ", not +1 or -1";
          }
        }
        if (k > 0 && !((s.z - sites[k - 1].z) * order > 0.)) {
          std::ostringstream m;
          m << "sites " << k - 1 << " and " << k << " (z = " << sites[k - 1].z << " and " << s.z
            << " mm) are not ordered " << (along ? "along" : "against") << " the motion of the particle: for a seed "
            << "with direction " << (initial.motion == z_direction::downstream ? "+1" : "-1") << " and a fit "
            << (along ? "along" : "against") << " the motion, z must " << (order > 0 ? "increase" : "decrease")
            << " strictly from site to site";
          return m.str();
        }
      }
      // Weights of the first pass given with the track: one per candidate, each in [0, 1]
      auto const& w0 = trk.initial_weights;
      if (!w0.empty()) {
        if (w0.size() != sites.size()) {
          return "the initial weights have " + std::to_string(w0.size()) + " sites, the track has "
               + std::to_string(sites.size());
        }
        for (std::size_t k = 0; k < sites.size(); ++k) {
          if (w0[k].size() != sites[k].candidates.size()) {
            return "the initial weights of site " + std::to_string(k) + " are " + std::to_string(w0[k].size())
                 + ", the site has " + std::to_string(sites[k].candidates.size()) + " candidates";
          }
          for (double w : w0[k]) {
            if (!(w >= 0. && w <= 1.)) {
              return "an initial weight of site " + std::to_string(k) + " is " + std::to_string(w) + ", not in [0, 1]";
            }
          }
        }
      }
      return std::nullopt;
    }

  } // namespace

  std::optional<std::string> check(const daf_config& cfg) {
    // The ranges of the library: an infinite chi2_cut (no cutoff) or final_prior_scale is valid, so the comparisons are
    // written here and not with the finite numbers of settings_checks.h. NaN fails each of them
    auto const problem = [](const char* key, const char* range, double v) {
      return fmt::format("'daf.{}' must be {}, got {}.", key, range, v);
    };
    // Empty: not set
    if (cfg.temperatures.empty()) {
      return std::string("'daf.temperatures' must be a nonempty array of numbers > 0, got [].");
    }
    for (double t : cfg.temperatures) {
      if (!(t > 0.)) {
        return problem("temperatures", "a nonempty array of numbers > 0", t);
      }
    }
    if (!(cfg.chi2_cut > 0.)) {
      return problem("chi2_cut", "a number > 0", cfg.chi2_cut);
    }
    if (auto p = sand::utils::integer("daf.max_iterations", cfg.max_iterations, 0)) {
      return p;
    }
    if (!(cfg.convergence_threshold > 0.)) {
      return problem("convergence_threshold", "a number > 0", cfg.convergence_threshold);
    }
    if (!(cfg.min_weight >= 0. && cfg.min_weight < 1.)) {
      return problem("min_weight", "a number >= 0 and < 1", cfg.min_weight);
    }
    if (cfg.initial_weights != daf_initial_weights::equal && cfg.initial_weights != daf_initial_weights::prediction) {
      return fmt::format("'daf.initial_weights' must be equal or prediction, got {}.",
                         static_cast<int>(cfg.initial_weights));
    }
    if (!(cfg.final_prior_scale >= 1.)) {
      return problem("final_prior_scale", "a number >= 1", cfg.final_prior_scale);
    }
    return std::nullopt;
  }

  std::vector<double> daf_weights(const std::vector<double>& chi2, double temperature, double chi2_cut) {
    double const minus_inf = -std::numeric_limits<double>::infinity();
    std::vector<double> a(chi2.size());
    double const a_cut = -chi2_cut / (2. * temperature);
    double top         = a_cut;
    for (std::size_t i = 0; i < chi2.size(); ++i) {
      a[i] = std::isfinite(chi2[i]) ? -chi2[i] / (2. * temperature) : minus_inf;
      top  = std::max(top, a[i]);
    }
    std::vector<double> w(chi2.size(), 0.);
    if (top == minus_inf) {
      return w;
    }
    double sum = std::exp(a_cut - top);
    for (std::size_t i = 0; i < a.size(); ++i) {
      w[i] = std::exp(a[i] - top);
      sum += w[i];
    }
    for (auto& x : w) {
      x /= sum;
    }
    return w;
  }

  daf_outcome daf_fit(track& trk, const state& seed, const fit_setup& setup, fit_direction dir) {
    // The result is rebuilt at each call; on failure it is left empty.
    trk.fit         = daf_result{};
    daf_result& res = trk.fit;
    auto fail       = [&trk](daf_status s, std::string reason) {
      trk.fit = daf_result{};
      return daf_outcome{s, std::move(reason)};
    };

    if (auto const problem = check_input(seed, trk, dir)) {
      return fail(daf_status::invalid_input, *problem);
    }
    // An electron, outside the energy-loss model, is a usage error, not a failure of this track: an exception, before
    // any propagation, whatever the material
    reject_electron(trk.particle, "sand::tracker::kalman::daf_fit");
    if (!positive_definite(seed.cov)) {
      return fail(daf_status::not_positive_definite, "the covariance of the seed is not positive definite");
    }

    auto const& sites = trk.sites;
    // The radiation lengths traversed by the track, for the logarithm of the Highland formula: computed here only,
    // once per fit, as the material along the straight line of the seed from the first to the last site. Every pass
    // and propagation, in both fit directions, takes it from the inputs built by make_inputs().
    double const dz = sites.front().z - seed.z;
    sand::pos_3d const first(seed.x() + seed.tx() * dz, seed.y() + seed.ty() * dz, sites.front().z);
    res.traversed_radiation_lengths =
        setup.propagation.material.radiation_lengths(first, seed.direction(), sites.back().z);
    auto const& settings   = setup.daf;
    auto const make_inputs = [&](const state& initial) {
      return fit_inputs{initial, sites, trk.particle, res.traversed_radiation_lengths, setup.propagation, settings};
    };
    fit_inputs const in = make_inputs(seed);

    // Weights of the first pass: those of the track if given, otherwise equal (1/n on the n candidates of a site) or
    // from the prediction of the seed.
    std::vector<std::vector<double>> weights(sites.size());
    if (!trk.initial_weights.empty()) {
      weights = trk.initial_weights;
    } else if (settings.initial_weights == daf_initial_weights::prediction) {
      auto const out = prediction_weights(in, settings.temperatures.front(), weights);
      if (out.status != daf_status::ok) {
        return fail(out.status, "first-pass weights: " + out.reason);
      }
    } else {
      for (std::size_t k = 0; k < sites.size(); ++k) {
        weights[k].assign(sites[k].candidates.size(), 1. / sites[k].candidates.size());
      }
    }

    // One pass of filter and smoother at temperature T with the current weights. On failure, the outcome is stored
    // in failure.
    daf_outcome failure{daf_status::ok, {}};
    auto do_pass = [&](double temperature, const fit_inputs& inputs) {
      auto out = run_pass(inputs, weights, res.iterations > 0 ? &res.states : nullptr, temperature);
      ++res.iterations;
      if (out.status != daf_status::ok) {
        failure = daf_outcome{out.status, "pass " + std::to_string(res.iterations) + ": " + out.reason};
        return false;
      }
      res.states        = std::move(out.smoothed);
      res.skipped_sites = std::move(out.skipped);
      res.chi2          = out.filter_chi2;
      res.residuals     = candidate_residuals(in, res.states);
      return true;
    };

    // One pass per temperature of the schedule: the first with the initial weights, the others with the weights
    // computed at their temperature from the previous pass.
    for (std::size_t p = 0; p < settings.temperatures.size(); ++p) {
      if (p > 0) {
        weights = weights_from_residuals(in, res.residuals, settings.temperatures[p]);
      }
      if (!do_pass(settings.temperatures[p], in)) {
        return fail(failure.status, std::move(failure.reason));
      }
    }
    // Then at T = 1 until the weights computed from the last pass are those it used.
    auto next     = weights_from_residuals(in, res.residuals, 1.);
    double change = weight_change(next, weights);
    for (int extra = 0; !(change < settings.convergence_threshold) && extra < settings.max_iterations; ++extra) {
      weights = next;
      if (!do_pass(1., in)) {
        return fail(failure.status, std::move(failure.reason));
      }
      next   = weights_from_residuals(in, res.residuals, 1.);
      change = weight_change(next, weights);
    }

    res.converged = change < settings.convergence_threshold;
    res.weights   = std::move(next);

    // Final pass at T = 1 with the converged weights fixed and the covariance of the seed inflated, so that the seed
    // (built from the same digits) does not count as an independent measurement.
    if (settings.final_prior_scale != 1.) {
      state diffuse = seed;
      diffuse.cov *= settings.final_prior_scale;
      fit_inputs const final_in = make_inputs(diffuse);
      weights = res.weights;
      if (!do_pass(1., final_in)) {
        return fail(failure.status, std::move(failure.reason));
      }
    }

    double sum_w      = 0.;
    res.smoothed_chi2 = 0.;
    for (std::size_t k = 0; k < sites.size(); ++k) {
      for (std::size_t i = 0; i < res.weights[k].size(); ++i) {
        res.smoothed_chi2 +=
            res.weights[k][i] * res.residuals[k][i] * res.residuals[k][i] / tdc_variance(sites[k].candidates[i]);
        sum_w += res.weights[k][i];
      }
    }
    res.ndf       = sum_w - static_cast<double>(state::s_dim);
    res.direction = dir;
    return daf_outcome{daf_status::ok, {}};
  }

} // namespace sand::tracker::kalman
