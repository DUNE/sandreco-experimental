#include "material_step.hpp"

#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  double layer_path_length(const sand::material_layer& l, double tx, double ty) {
    return l.thickness * std::sqrt(1. + tx * tx + ty * ty);
  }

  void mixture_capacity_exceeded(std::size_t capacity) {
    UFW_EXCEPT(std::length_error,
               fmt::format("sand::tracker::kalman::add_component: the mixture has already {} components", capacity));
  }

  namespace {

    // Implicit midpoint by fixed-point iteration, E_b = E_a - s L f((E_a + E_b) / 2), f = dE/dx: the contraction
    // factor L |f'| / 2 is tiny for thin layers, and the iteration converges in a few steps (see the test
    // implicit_midpoint_iterations). Near the end of the range the explicit start overshoots and the iteration then
    // converges slowly, with a contraction factor of about 0.56: at most 126 iterations in the 1.5e8 material steps of
    // the fits of all the 20 gun samples (stopping protons of 100 and 200 MeV), and 126 also for a proton that stops
    // just beyond a graphite layer, the worst case found. The cap is safely above them; if it is ever reached the step
    // fails as for a particle that stops (a non-converged energy is never used), and a Newton step with the derivative
    // of dE/dx already computed for the Jacobian is the remedy.
    constexpr int s_max_midpoint_iterations = 200;   // maximum number of iterations
    constexpr double s_midpoint_tolerance   = 1e-14; // relative tolerance on the energy, |E_b(n+1) - E_b(n)| / E_a

  } // namespace

  namespace detail {

    std::optional<double> midpoint_iteration(double ea, const sand::particle& particle, const sand::material_layer& l,
                                             double len, double s, int max_iterations) {
      double const mass = particle.mass;
      auto dedx_at      = [&](double e) -> double {
        if (e <= mass) {
          return -1.;
        }
        return bethe_bloch(std::sqrt(e * e - mass * mass), particle, l);
      };
      double f0 = dedx_at(ea);
      if (!(f0 > 0.) || !std::isfinite(f0)) {
        return std::nullopt;
      }
      double eb      = ea - s * len * f0;
      bool converged = false;
      for (int it = 0; it < max_iterations; ++it) {
        double const em = 0.5 * (ea + eb);
        double const f  = dedx_at(em);
        if (!(f > 0.) || !std::isfinite(f) || eb <= mass) {
          return std::nullopt;
        }
        double const next = ea - s * len * f;
        converged         = std::abs(next - eb) < s_midpoint_tolerance * ea;
        eb                = next;
        if (converged) {
          break;
        }
      }
      if (!converged) {
        UFW_DEBUG("sand::tracker::kalman: the implicit-midpoint iteration of the energy loss did not converge in {} "
                  "iterations (E = {} MeV, path {} mm in {}, loss sign {}): no result, as for a particle that stops",
                  max_iterations, ea, len, l.material.name, s);
        return std::nullopt;
      }
      if (eb <= mass) {
        return std::nullopt;
      }
      return eb;
    }

  } // namespace detail

  namespace {

    // Midpoint energy returned by energy_loss_step() for a particle that stops: energies are positive
    constexpr double s_stopped = -1.;

    // The energy-loss part of material_step_mixture() for one component (see its documentation), written in res: par,
    // F, the q/p element of the noise, energy_change and energy_variance. Returns the midpoint energy of the continuous
    // part [MeV], or s_stopped if the particle stops in the layer (res is then unspecified). The effects are written
    // in place, so that the 6 x 6 matrices are not copied.
    double energy_loss_step(const state::vector_t& par, const sand::material_layer& l, const sand::particle& particle,
                            double s, double len, const energy_loss_component& c, material_effects& res) {
      res.par           = par;
      res.F             = ROOT::Math::SMatrixIdentity();
      double const qop0 = par[state::QOP];
      double const tx   = par[state::TX];
      double const ty   = par[state::TY];
      double const mass = particle.mass;
      double const z    = c.kept_fraction;
      double const vz   = c.kept_fraction_variance;
      double const q    = qop0 > 0 ? std::abs(particle.charge) : -std::abs(particle.charge); // signed charge [e]
      double const p0   = std::abs(particle.charge) / std::abs(qop0);                        // p = |q| / |q/p|
      double const e0   = std::sqrt(p0 * p0 + mass * mass);
      // Energy at the start of the continuous part: along the motion the fraction z applies after it, against the
      // motion it is inverted first
      double const ea = s > 0 ? e0 : e0 / z;
      if (ea <= mass) {
        return s_stopped;
      }

      auto dedx_at = [&](double e) -> double {
        if (e <= mass) {
          return -1.;
        }
        return bethe_bloch(std::sqrt(e * e - mass * mass), particle, l);
      };

      std::optional<double> const mid = detail::midpoint_iteration(ea, particle, l, len, s, s_max_midpoint_iterations);
      if (!mid) {
        return s_stopped;
      }
      double const eb = *mid;
      double const em = 0.5 * (ea + eb);
      double const f  = dedx_at(em);
      if (!(f > 0.) || !std::isfinite(f)) {
        return s_stopped;
      }
      // Energy after the step: along the motion the fraction z applies at the end
      double const e1 = s > 0 ? z * eb : eb;
      if (e1 <= mass) {
        return s_stopped;
      }
      double const p1 = std::sqrt(e1 * e1 - mass * mass);

      // df/dE by central differences, step relative to the kinetic energy at the midpoint
      double const h  = 1e-4 * (em - mass);
      double const fp = (dedx_at(em + h) - dedx_at(em - h)) / (2. * h);

      double const den     = 1. + 0.5 * s * len * fp;
      double const db_da   = (1. - 0.5 * s * len * fp) / den; // d(eb)/d(ea) of the continuous part
      double const db_dl   = -s * f / den;                    // d(eb)/dL of the continuous part
      double const de1_de0 = s > 0 ? z * db_da : db_da / z;
      double const de1_dl  = s > 0 ? z * db_dl : db_dl;
      double const dq1_de1 = -q * e1 / (p1 * p1 * p1);
      double const n       = std::sqrt(1. + tx * tx + ty * ty);

      res.par[state::QOP]           = q / p1;
      res.F(state::QOP, state::QOP) = (e1 * p0 * p0 * p0) / (e0 * p1 * p1 * p1) * de1_de0;
      res.F(state::QOP, state::TX)  = dq1_de1 * de1_dl * l.thickness * tx / n;
      res.F(state::QOP, state::TY)  = dq1_de1 * de1_dl * l.thickness * ty / n;
      res.energy_change = e1 - e0;

      // Fluctuations of the continuous loss at the midpoint, the same in both directions:
      // var(q/p) = (d(q/p)/dE)^2 var(E)
      double const pm     = std::sqrt(em * em - mass * mass);
      double const dq_de  = -q * em / (pm * pm * pm);
      res.energy_variance = bohr_energy_variance(pm, particle, l, len);
      res.noise(state::QOP, state::QOP) = dq_de * dq_de * res.energy_variance;
      if (vz > 0.) {
        // Fluctuations of z, var(E) = Ec^2 var(z) on the energy Ec that z multiplies along the motion. Along the
        // motion they are on e1; against it on ea = e0 / z, var(ea) = e0^2 var(z) / z^4, carried to e1 by db/da.
        double const ec     = s > 0 ? eb : ea;
        double const var_e1 = s > 0 ? ec * ec * vz : db_da * db_da * e0 * e0 * vz / (z * z * z * z);
        res.noise(state::QOP, state::QOP) += dq1_de1 * dq1_de1 * var_e1;
        res.energy_variance += ec * ec * vz;
      }
      return em;
    }

    bool positive_finite(double x) { return x > 0. && std::isfinite(x); }

    // material_step_mixture() for a hypothesis, a model and traversed radiation lengths already checked
    material_mixture checked_step_mixture(const state::vector_t& par, const sand::material_layer& l,
                                          const sand::particle& particle, int loss_sign,
                                          const energy_loss_mixture& model, double traversed_radiation_lengths) {
      material_mixture res;
      double const tx  = par[state::TX];
      double const ty  = par[state::TY];
      double const len = layer_path_length(l, tx, ty);
      if (par[state::QOP] == 0. || len <= 0.) {
        material_effects unchanged;
        unchanged.par = par;
        unchanged.F   = ROOT::Math::SMatrixIdentity();
        for (auto const& c : model) {
          res.push_back({c.weight, unchanged});
        }
        return res;
      }

      // Energy loss of each component, in place in res. Multiple scattering is the same for all components: at the
      // midpoint energy of the only component that does not stop, or at the mean of the midpoint energies weighted by
      // the weights.
      std::size_t alive = 0;
      double w_sum      = 0.;
      double w_em       = 0.;
      double em         = 0.;
      for (auto const& m : model) {
        auto& c          = res.emplace_back();
        c.weight         = m.weight;
        double const emk = energy_loss_step(par, l, particle, loss_sign, len, m, c.effects.emplace());
        if (emk != s_stopped) {
          ++alive;
          em = emk;
          w_sum += m.weight;
          w_em += m.weight * emk;
        } else {
          c.effects.reset();
        }
      }
      if (alive == 0) {
        return res;
      }
      if (alive > 1) {
        em = w_em / w_sum;
      }
      double const pm    = std::sqrt(em * em - particle.mass * particle.mass);
      double const theta = highland_theta0(pm, particle, len, l.material.radiation_length, traversed_radiation_lengths);
      for (auto& c : res) {
        if (c.effects) {
          double const qq                          = c.effects->noise(state::QOP, state::QOP);
          c.effects->noise           = scattering_noise(theta, tx, ty);
          c.effects->noise(state::QOP, state::QOP) = qq;
        }
      }
      return res;
    }

  } // namespace

  material_mixture material_step_mixture(const state::vector_t& par, const sand::material_layer& l,
                                         const sand::particle& particle, int loss_sign,
                                         const energy_loss_mixture& model, double traversed_radiation_lengths) {
    reject_electron(particle, "sand::tracker::kalman::material_step");
    check_traversed_radiation_lengths(traversed_radiation_lengths, "sand::tracker::kalman::material_step_mixture");
    if (model.empty()) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::material_step_mixture: the energy-loss model is empty");
    }
    for (auto const& c : model) {
      if (!positive_finite(c.weight) || !positive_finite(c.kept_fraction) || !(c.kept_fraction_variance >= 0.)
          || !std::isfinite(c.kept_fraction_variance)) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::material_step_mixture: an energy-loss component needs a positive weight, "
                   "a positive kept fraction and a variance >= 0, all finite");
      }
    }
    return checked_step_mixture(par, l, particle, loss_sign, model, traversed_radiation_lengths);
  }

  std::optional<material_effects> reduce_material_mixture(const material_mixture& mixture) {
    if (mixture.empty()) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::reduce_material_mixture: the mixture is empty");
    }
    const material_effects* first = nullptr;
    std::size_t alive             = 0;
    double w_sum                  = 0.;
    for (auto const& c : mixture) {
      if (!positive_finite(c.weight)) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::reduce_material_mixture: the weights must be positive and finite");
      }
      if (c.effects) {
        if (!first) {
          first = &*c.effects;
        }
        ++alive;
        w_sum += c.weight;
      }
    }
    if (alive == 0) {
      return std::nullopt;
    }
    if (alive == 1) {
      return *first;
    }
    for (auto const& c : mixture) {
      if (!c.effects) {
        continue;
      }
      for (unsigned i = 0; i < first->par.kSize; ++i) {
        if (i != state::QOP && !(c.effects->par[i] == first->par[i])) {
          UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::reduce_material_mixture: the components differ in "
                                            "a parameter other than q/p");
        }
      }
    }

    material_effects res;
    res.par       = first->par;
    double qop    = 0.;
    double change = 0.;
    for (auto const& c : mixture) {
      if (c.effects) {
        double const w = c.weight / w_sum;
        qop += w * c.effects->par[state::QOP];
        change += w * c.effects->energy_change;
        res.F += w * c.effects->F;
        res.noise += w * c.effects->noise;
        res.energy_variance += w * c.effects->energy_variance;
      }
    }
    for (auto const& c : mixture) {
      if (c.effects) {
        double const w  = c.weight / w_sum;
        double const dq = c.effects->par[state::QOP] - qop;
        double const de = c.effects->energy_change - change;
        res.noise(state::QOP, state::QOP) += w * dq * dq;
        res.energy_variance += w * de * de;
      }
    }
    res.par[state::QOP] = qop;
    res.energy_change = change;
    return res;
  }

  std::optional<material_effects> material_step(const state::vector_t& par, const sand::material_layer& l,
                                                const sand::particle& particle, int loss_sign,
                                                double traversed_radiation_lengths) {
    reject_electron(particle, "sand::tracker::kalman::material_step");
    check_traversed_radiation_lengths(traversed_radiation_lengths, "sand::tracker::kalman::material_step");
    // The model of energy_loss_model() is valid by construction: it is not checked again
    double const len = layer_path_length(l, par[state::TX], par[state::TY]);
    return reduce_material_mixture(checked_step_mixture(
        par, l, particle, loss_sign, energy_loss_model(particle, l, len), traversed_radiation_lengths));
  }

} // namespace sand::tracker::kalman
