#include <kalman/material.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  double layer_path_length(const sand::material_layer& l, double tx, double ty) {
    return l.thickness * std::sqrt(1. + tx * tx + ty * ty);
  }

  double highland_theta0(double p, const particle_hypothesis& hyp, double length, double x0,
                         double traversed_radiation_lengths) {
    if (length <= 0. || p <= 0. || !std::isfinite(p)) {
      return 0.;
    }
    double const z    = hyp.abs_charge;
    double const beta = p / std::sqrt(p * p + hyp.mass * hyp.mass);
    double const t    = length / x0;
    // The logarithm on the radiation lengths traversed by the track, at least this layer: with T <= t, the formula of
    // the layer alone
    double const big_t = std::max(traversed_radiation_lengths, t);
    double const corr  = 1. + s_highland_log_coefficient * std::log(big_t * z * z / (beta * beta));
    return std::max(0., s_highland_e0 / (beta * p) * z * std::sqrt(t) * corr);
  }

  void check_traversed_radiation_lengths(double traversed_radiation_lengths, const char* caller) {
    // Written with ! so that NaN is rejected too
    if (!(traversed_radiation_lengths >= 0.) || !std::isfinite(traversed_radiation_lengths)) {
      UFW_EXCEPT(
          std::invalid_argument,
          fmt::format("{}: the traversed radiation lengths for the Highland formula must be zero or positive and "
                      "finite, got {}",
                      caller, traversed_radiation_lengths));
    }
  }

  sym_matrix_t scattering_noise(double theta0, double tx, double ty) {
    double const n2 = 1. + tx * tx + ty * ty;
    double const t2 = theta0 * theta0 * n2;
    sym_matrix_t q;
    q(TX, TX) = t2 * (1. + tx * tx);
    q(TY, TY) = t2 * (1. + ty * ty);
    q(TX, TY) = t2 * tx * ty;
    return q;
  }

  double density_effect_delta(double beta_gamma, const sand::density_effect& d) {
    if (!d.enabled() || beta_gamma <= 0.) {
      return 0.;
    }
    double const two_ln10 = 2. * std::log(10.);
    double const x        = std::log10(beta_gamma);
    if (x >= d.x1) {
      return two_ln10 * x - d.c_bar;
    }
    if (x >= d.x0) {
      return two_ln10 * x - d.c_bar + d.a * std::pow(d.x1 - x, d.k);
    }
    return d.delta0 * std::pow(10., 2. * (x - d.x0));
  }

  double bethe_bloch(double p, const particle_hypothesis& hyp, const sand::material_layer& l) {
    double const me    = CLHEP::electron_mass_c2;
    double const mass  = hyp.mass;
    double const z2    = hyp.abs_charge * hyp.abs_charge;
    double const e     = std::sqrt(p * p + mass * mass);
    double const beta2 = p * p / (e * e);
    double const bg2   = p * p / (mass * mass);
    double const tmax  = max_energy_transfer(p, hyp);
    double const arg   = 2. * me * bg2 * tmax / (l.material.mean_excitation * l.material.mean_excitation);
    double const delta = density_effect_delta(p / mass, l.material.sternheimer);
    // K [MeV mm2/mol] * Z/A [mol/g] * rho [g/cm3] is in MeV mm2/cm3: dividing by CLHEP::cm3 (mm3 per cm3) gives MeV/mm.
    double const k_rho = s_bethe_k * l.material.z_over_a * l.material.density / CLHEP::cm3;
    return k_rho * z2 / beta2 * (0.5 * std::log(arg) - beta2 - 0.5 * delta);
  }

  double max_energy_transfer(double p, const particle_hypothesis& hyp) {
    double const me    = CLHEP::electron_mass_c2;
    double const mass  = hyp.mass;
    double const e     = std::sqrt(p * p + mass * mass);
    double const bg2   = p * p / (mass * mass);
    double const gamma = e / mass;
    double const r     = me / mass;
    return 2. * me * bg2 / (1. + 2. * gamma * r + r * r);
  }

  double landau_xi(double p, const particle_hypothesis& hyp, const sand::material_layer& l, double length) {
    if (!(length > 0.)) {
      return 0.;
    }
    double const beta2 = p * p / (p * p + hyp.mass * hyp.mass);
    // As in bethe_bloch(): K Z/A rho / CLHEP::cm3 is in MeV/mm
    double const k_rho = s_bethe_k * l.material.z_over_a * l.material.density / CLHEP::cm3;
    return 0.5 * k_rho * hyp.abs_charge * hyp.abs_charge * length / beta2;
  }

  double bohr_energy_variance(double p, const particle_hypothesis& hyp, const sand::material_layer& l, double length) {
    double const beta2 = p * p / (p * p + hyp.mass * hyp.mass);
    return landau_xi(p, hyp, l, length) * max_energy_transfer(p, hyp) * (1. - 0.5 * beta2);
  }

  energy_loss ionisation_energy_loss(double p, const particle_hypothesis& hyp, const sand::material_layer& l,
                                     double length) {
    return {bethe_bloch(p, hyp, l), bohr_energy_variance(p, hyp, l, length)};
  }

  void mixture_capacity_exceeded(std::size_t capacity) {
    UFW_EXCEPT(std::length_error,
               fmt::format("sand::tracker::kalman::add_component: the mixture has already {} components", capacity));
  }

  void check_energy_loss_hypothesis(const particle_hypothesis& hyp, const char* caller) {
    // Not written with !: a NaN mass is left to the checks of the validity of the hypothesis
    if (hyp.mass < s_min_heavy_particle_mass) {
      UFW_EXCEPT(
          std::invalid_argument,
          fmt::format("{}: the particle hypothesis has mass {} MeV, below {} MeV: the energy loss of the "
                      "library is that of heavy charged particles, and electrons and positrons are not supported "
                      "until their energy-loss model exists (issue 174)",
                      caller, hyp.mass / CLHEP::MeV, s_min_heavy_particle_mass / CLHEP::MeV));
    }
  }

  energy_loss_mixture energy_loss_model(const particle_hypothesis& hyp, const sand::material_layer&, double) {
    check_energy_loss_hypothesis(hyp, "sand::tracker::kalman::energy_loss_model");
    // Ionisation, the only process today: one component. Issue 174 returns the Bethe-Heitler mixture for e+-.
    return {energy_loss_component{1.}};
  }

  int energy_loss_sign(int direction, double z_from, double z_to) {
    int const dz = z_to >= z_from ? +1 : -1;
    return dz == direction ? +1 : -1;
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

    midpoint_solution midpoint_iteration(double ea, const particle_hypothesis& hyp, const sand::material_layer& l,
                                         double len, double s, int max_iterations) {
      double const mass = hyp.mass;
      auto dedx_at      = [&](double e) -> double {
        if (e <= mass) {
          return -1.;
        }
        return ionisation_energy_loss(std::sqrt(e * e - mass * mass), hyp, l, len).rate;
      };
      midpoint_solution res;
      double f0 = dedx_at(ea);
      if (!(f0 > 0.) || !std::isfinite(f0)) {
        return res;
      }
      double eb      = ea - s * len * f0;
      bool converged = false;
      for (int it = 0; it < max_iterations; ++it) {
        res.iterations  = it + 1;
        double const em = 0.5 * (ea + eb);
        double const f  = dedx_at(em);
        if (!(f > 0.) || !std::isfinite(f) || eb <= mass) {
          return res;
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
        res.status = midpoint_status::not_converged;
        return res;
      }
      if (eb <= mass) {
        return res;
      }
      res.energy = eb;
      res.status = midpoint_status::converged;
      return res;
    }

  } // namespace detail

  namespace {

    // Midpoint energy returned by energy_loss_step() for a particle that stops: energies are positive
    constexpr double s_stopped = -1.;

    // The energy-loss part of material_step_mixture() for one component (see its documentation), written in res: par,
    // F, the q/p element of the noise, energy_change and energy_variance. Returns the midpoint energy of the continuous
    // part [MeV], or s_stopped if the particle stops in the layer (res is then unspecified). The effects are written
    // in place, so that the 6 x 6 matrices are not copied.
    double energy_loss_step(const vector_t& par, const sand::material_layer& l, const particle_hypothesis& hyp,
                            double s, double len, const energy_loss_component& c, material_effects& res) {
      res.par           = par;
      res.F             = ROOT::Math::SMatrixIdentity();
      double const qop0 = par[QOP];
      double const tx   = par[TX];
      double const ty   = par[TY];
      double const mass = hyp.mass;
      double const z    = c.kept_fraction;
      double const vz   = c.kept_fraction_variance;
      double const q    = qop0 > 0 ? hyp.abs_charge : -hyp.abs_charge; // signed charge [e]
      double const p0   = hyp.abs_charge / std::abs(qop0);             // p = |q| / |q/p|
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
        return ionisation_energy_loss(std::sqrt(e * e - mass * mass), hyp, l, len).rate;
      };

      midpoint_solution const mid = detail::midpoint_iteration(ea, hyp, l, len, s, s_max_midpoint_iterations);
      if (mid.status != midpoint_status::converged) {
        return s_stopped;
      }
      double const eb = mid.energy;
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

      res.par[QOP]      = q / p1;
      res.F(QOP, QOP)   = (e1 * p0 * p0 * p0) / (e0 * p1 * p1 * p1) * de1_de0;
      res.F(QOP, TX)    = dq1_de1 * de1_dl * l.thickness * tx / n;
      res.F(QOP, TY)    = dq1_de1 * de1_dl * l.thickness * ty / n;
      res.energy_change = e1 - e0;

      // Fluctuations of the continuous loss at the midpoint, the same in both directions:
      // var(q/p) = (d(q/p)/dE)^2 var(E)
      double const pm     = std::sqrt(em * em - mass * mass);
      double const dq_de  = -q * em / (pm * pm * pm);
      res.energy_variance = ionisation_energy_loss(pm, hyp, l, len).variance;
      res.noise(QOP, QOP) = dq_de * dq_de * res.energy_variance;
      if (vz > 0.) {
        // Fluctuations of z, var(E) = Ec^2 var(z) on the energy Ec that z multiplies along the motion. Along the
        // motion they are on e1; against it on ea = e0 / z, var(ea) = e0^2 var(z) / z^4, carried to e1 by db/da.
        double const ec     = s > 0 ? eb : ea;
        double const var_e1 = s > 0 ? ec * ec * vz : db_da * db_da * e0 * e0 * vz / (z * z * z * z);
        res.noise(QOP, QOP) += dq1_de1 * dq1_de1 * var_e1;
        res.energy_variance += ec * ec * vz;
      }
      return em;
    }

    bool positive_finite(double x) { return x > 0. && std::isfinite(x); }

    // Same check as propagate(): written with ! so that NaN is rejected too; then the hypotheses outside the model
    void check_hypothesis(const particle_hypothesis& hyp) {
      if (!(hyp.abs_charge > 0.) || !(hyp.mass >= 0.)) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::material_step: the particle hypothesis needs abs_charge > 0 "
                   "and mass >= 0");
      }
      check_energy_loss_hypothesis(hyp, "sand::tracker::kalman::material_step");
    }

    // material_step_mixture() for a hypothesis, a model and traversed radiation lengths already checked
    material_mixture checked_step_mixture(const vector_t& par, const sand::material_layer& l,
                                          const particle_hypothesis& hyp, int loss_sign,
                                          const energy_loss_mixture& model, double traversed_radiation_lengths) {
      material_mixture res;
      double const tx  = par[TX];
      double const ty  = par[TY];
      double const len = layer_path_length(l, tx, ty);
      if (par[QOP] == 0. || len <= 0.) {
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
        double const emk = energy_loss_step(par, l, hyp, loss_sign, len, m, c.effects.emplace());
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
      double const pm    = std::sqrt(em * em - hyp.mass * hyp.mass);
      double const theta = highland_theta0(pm, hyp, len, l.material.radiation_length, traversed_radiation_lengths);
      for (auto& c : res) {
        if (c.effects) {
          double const qq            = c.effects->noise(QOP, QOP);
          c.effects->noise           = scattering_noise(theta, tx, ty);
          c.effects->noise(QOP, QOP) = qq;
        }
      }
      return res;
    }

  } // namespace

  material_mixture material_step_mixture(const vector_t& par, const sand::material_layer& l,
                                         const particle_hypothesis& hyp, int loss_sign,
                                         const energy_loss_mixture& model, double traversed_radiation_lengths) {
    check_hypothesis(hyp);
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
    return checked_step_mixture(par, l, hyp, loss_sign, model, traversed_radiation_lengths);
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
        if (i != QOP && !(c.effects->par[i] == first->par[i])) {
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
        qop += w * c.effects->par[QOP];
        change += w * c.effects->energy_change;
        res.F += w * c.effects->F;
        res.noise += w * c.effects->noise;
        res.energy_variance += w * c.effects->energy_variance;
      }
    }
    for (auto const& c : mixture) {
      if (c.effects) {
        double const w  = c.weight / w_sum;
        double const dq = c.effects->par[QOP] - qop;
        double const de = c.effects->energy_change - change;
        res.noise(QOP, QOP) += w * dq * dq;
        res.energy_variance += w * de * de;
      }
    }
    res.par[QOP]      = qop;
    res.energy_change = change;
    return res;
  }

  midpoint_solution implicit_midpoint_energy(double energy, const particle_hypothesis& hyp,
                                             const sand::material_layer& l, double length, int loss_sign) {
    check_hypothesis(hyp);
    return detail::midpoint_iteration(energy, hyp, l, length, loss_sign, s_max_midpoint_iterations);
  }

  std::optional<material_effects> material_step(const vector_t& par, const sand::material_layer& l,
                                                const particle_hypothesis& hyp, int loss_sign,
                                                double traversed_radiation_lengths) {
    check_hypothesis(hyp);
    check_traversed_radiation_lengths(traversed_radiation_lengths, "sand::tracker::kalman::material_step");
    // The model of energy_loss_model() is valid by construction: it is not checked again
    double const len = layer_path_length(l, par[TX], par[TY]);
    return reduce_material_mixture(
        checked_step_mixture(par, l, hyp, loss_sign, energy_loss_model(hyp, l, len), traversed_radiation_lengths));
  }

} // namespace sand::tracker::kalman
