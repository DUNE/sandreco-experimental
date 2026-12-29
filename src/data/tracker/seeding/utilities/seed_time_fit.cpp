#include "seed_time_fit.hpp"
#include "../seed_fit_interface.hpp"

#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>

#include <ufw/utils.hpp>

#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace sand::tracker::seeding {

  namespace kf = sand::tracker::kalman;
  namespace su = sand::utils;

  namespace {

    /// Predictions of the wires for a state of the seed plane
    struct evaluation {
      std::vector<double> residuals; ///< TDC - prediction [ns]
      std::vector<double> variances; ///< Variances of the TDC [ns^2]
      std::vector<state::vector_t> H; ///< Derivatives of the predictions with respect to the state of the seed plane
      std::vector<int> sides;        ///< Sign of the distance of closest approach
    };

    std::optional<evaluation> evaluate(const state& s, const std::vector<kf::located_hit>& wires,
                                       const sand::magnetic_field& field, double max_step) {
      evaluation e;
      e.residuals.reserve(wires.size());
      e.variances.reserve(wires.size());
      e.H.reserve(wires.size());
      e.sides.reserve(wires.size());
      for (auto const& h : wires) {
        auto const there =
            kf::propagate_to_plane_without_material(s, h.wire->z(), s_seed_time_particle, field, max_step);
        if (!there) {
          return std::nullopt;
        }
        int const side      = kf::wire_side(there->state, *h.wire);
        auto const expected = kf::expected_tdc(there->state, *h.wire, side, h.calibration);
        e.residuals.push_back(h.tdc - expected.value);
        e.variances.push_back(h.calibration.time_resolution * h.calibration.time_resolution);
        e.H.push_back(expected.derivatives * there->jacobian);
        e.sides.push_back(side);
      }
      return e;
    }

  } // namespace

  namespace {

    /// One Gauss-Newton fit from the state start, with the prior centred on initial
    fit_result fit_from(const state& initial, const state& start, const std::vector<kf::located_hit>& wires,
                        const sand::magnetic_field& field, double max_step, const fit_config& cfg) {
      fit_result r;
      if (wires.empty()) {
        r.reason = "no wires";
        return r;
      }
      state p         = start;
      p.cov           = state::sym_matrix_t();
      p.par[state::T] = 0.;
      // First time: median of the times of the wires with the initial state
      auto e = evaluate(p, wires, field, max_step);
      if (!e) {
        r.reason = "propagation failed";
        return r;
      }
      p.par[state::T] = TMath::Median(static_cast<Long64_t>(e->residuals.size()), e->residuals.data());
      for (auto& x : e->residuals) {
        x -= p.par[state::T];
      }
      state::vector_t prior_inv;
      prior_inv[state::X] = prior_inv[state::Y] = 1. / (cfg.prior_position * cfg.prior_position);
      prior_inv[state::TX] = prior_inv[state::TY] = 1. / (cfg.prior_slope * cfg.prior_slope);
      prior_inv[state::QOP]                       = 1. / (cfg.prior_qop * cfg.prior_qop);
      prior_inv[state::T]                         = 0.;
      // Normal matrix and gradient of the chi2 (with the prior) at the state p
      auto const normal = [&](const evaluation& ev, state::sym_matrix_t& N, state::vector_t& g) {
        N = state::sym_matrix_t();
        g = state::vector_t();
        for (unsigned k = 0; k < state::s_dim; ++k) {
          N(k, k) = prior_inv[k];
          g[k]    = prior_inv[k] * (initial.par[k] - p.par[k]);
        }
        for (std::size_t i = 0; i < wires.size(); ++i) {
          auto const& H = ev.H[i];
          for (unsigned a = 0; a < state::s_dim; ++a) {
            g[a] += H[a] * ev.residuals[i] / ev.variances[i];
            for (unsigned b = 0; b <= a; ++b) {
              N(a, b) += H[a] * H[b] / ev.variances[i];
            }
          }
        }
      };
      state::sym_matrix_t cov;
      state::vector_t g;
      for (int it = 1; it <= cfg.max_iterations; ++it) {
        normal(*e, cov, g);
        if (!cov.Invert()) {
          r.reason = "singular normal matrix";
          return r;
        }
        state::vector_t const delta = cov * g;
        p.par += delta;
        e = evaluate(p, wires, field, max_step);
        if (!e) {
          r.reason = "propagation failed";
          return r;
        }
        r.iterations = it;
        if (std::abs(delta[state::T]) < cfg.convergence) {
          r.ok = true;
          break;
        }
      }
      if (!r.ok) {
        r.reason = "not converged";
        return r;
      }
      normal(*e, cov, g);
      if (!cov.Invert()) {
        r.ok     = false;
        r.reason = "singular normal matrix";
        return r;
      }
      r.state     = p;
      r.state.cov = cov;
      r.chi2      = 0.;
      r.sides     = e->sides;
      for (std::size_t i = 0; i < wires.size(); ++i) {
        r.chi2 += e->residuals[i] * e->residuals[i] / e->variances[i];
      }
      r.ndf = static_cast<int>(wires.size()) - static_cast<int>(state::s_dim);
      return r;
    }

  } // namespace

  fit_result fit_seed(const state& initial, const std::vector<kf::located_hit>& wires,
                      const sand::magnetic_field& field, double max_step, const fit_config& cfg,
                      const sand::dir_3d& shift) {
    std::vector<fit_result> fits;
    std::string reason;
    for (double off : cfg.start_offsets) {
      state start = initial;
      start.par[state::X] += off * shift.x();
      start.par[state::Y] += off * shift.y();
      auto f = fit_from(initial, start, wires, field, max_step, cfg);
      if (f.ok) {
        fits.push_back(std::move(f));
      } else if (reason.empty()) {
        reason = f.reason;
      }
    }
    if (fits.empty()) {
      fit_result r;
      r.reason = reason;
      return r;
    }
    // The smallest chi2, the first start among equals
    std::size_t best = 0;
    for (std::size_t k = 1; k < fits.size(); ++k) {
      if (fits[k].chi2 < fits[best].chi2) {
        best = k;
      }
    }
    fit_result r = std::move(fits[best]);
    r.converged  = static_cast<int>(fits.size());
    r.ambiguity  = 0.;
    for (std::size_t k = 0; k < fits.size(); ++k) {
      if (k != best && fits[k].chi2 <= r.chi2 + cfg.ambiguity_chi2) {
        r.ambiguity = std::max(r.ambiguity, std::abs(fits[k].state.t() - r.state.t()));
      }
    }
    return r;
  }

  // The checks of the settings. Each names the key of the configuration of sand::tracker::seeding::seed_builder, so
  // that the builder can report it as it is.

  std::optional<std::string> check(const fit_config& cfg) {
    if (auto p = su::first({su::integer("fit.max_iterations", cfg.max_iterations, 1),
                            su::number("fit.convergence", cfg.convergence, 0., false),
                            su::number("fit.prior_position", cfg.prior_position, 0., false),
                            su::number("fit.prior_slope", cfg.prior_slope, 0., false),
                            su::number("fit.prior_qop", cfg.prior_qop, 0., false)})) {
      return p;
    }
    // Empty: not set
    if (cfg.start_offsets.empty()) {
      return std::string("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got [].");
    }
    for (double x : cfg.start_offsets) {
      if (!std::isfinite(x)) {
        return fmt::format("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got {}.", x);
      }
    }
    return su::number("fit.ambiguity_chi2", cfg.ambiguity_chi2, 0., true);
  }

} // namespace sand::tracker::seeding
