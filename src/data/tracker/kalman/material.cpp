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

  double highland_theta0(double p, const particle_hypothesis& hyp, double length, double x0) {
    if (length <= 0. || p <= 0. || !std::isfinite(p)) {
      return 0.;
    }
    double const z    = hyp.abs_charge;
    double const beta = p / std::sqrt(p * p + hyp.mass * hyp.mass);
    double const t    = length / x0;
    double const corr = 1. + s_highland_log_coefficient * std::log(t * z * z / (beta * beta));
    return std::max(0., s_highland_e0 / (beta * p) * z * std::sqrt(t) * corr);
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

  energy_loss_mixture energy_loss_model(const particle_hypothesis&, const sand::material_layer&, double) {
    // Ionisation, the only process today: one component. Issue 174 combines it with the bremsstrahlung of e+-.
    return {energy_loss_component{1., &ionisation_energy_loss}};
  }

  energy_loss_mixture combine_energy_loss(const energy_loss_mixture& a, const energy_loss_mixture& b) {
    energy_loss_mixture res;
    res.reserve(a.size() * b.size());
    for (auto const& ca : a) {
      for (auto const& cb : b) {
        if (!ca.continuous || !cb.continuous) {
          UFW_EXCEPT(std::invalid_argument,
                     "sand::tracker::kalman::combine_energy_loss: a component has an empty continuous loss");
        }
        continuous_energy_loss sum = [fa = ca.continuous, fb = cb.continuous](double p, const particle_hypothesis& hyp,
                                                                              const sand::material_layer& l,
                                                                              double length) -> energy_loss {
          auto const ea = fa(p, hyp, l, length);
          auto const eb = fb(p, hyp, l, length);
          return {ea.rate + eb.rate, ea.variance + eb.variance};
        };
        double const za = ca.kept_fraction;
        double const zb = cb.kept_fraction;
        double const va = ca.kept_fraction_variance;
        double const vb = cb.kept_fraction_variance;
        res.push_back({ca.weight * cb.weight, std::move(sum), za * zb, za * za * vb + zb * zb * va + va * vb});
      }
    }
    return res;
  }

  int energy_loss_sign(int direction, double z_from, double z_to) {
    int const dz = z_to >= z_from ? +1 : -1;
    return dz == direction ? +1 : -1;
  }

  namespace {

    // The energy-loss part of material_step_mixture() for one component (see its documentation), written in res: par,
    // F, the q/p element of the noise, energy_change and energy_variance. Returns the midpoint energy of the continuous
    // part [MeV], or nothing if the particle stops in the layer (res is then unspecified). The effects are written in
    // place, so that the 6 x 6 matrices are not copied.
    std::optional<double> energy_loss_step(const vector_t& par, const sand::material_layer& l,
                                           const particle_hypothesis& hyp, double s, double len,
                                           const energy_loss_component& c, material_effects& res) {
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
        return std::nullopt;
      }

      auto dedx_at = [&](double e) -> double {
        if (e <= mass) {
          return -1.;
        }
        return c.continuous(std::sqrt(e * e - mass * mass), hyp, l, len).rate;
      };

      // Implicit midpoint by fixed-point iteration: the contraction factor L f'/2 is tiny for thin layers.
      double f0 = dedx_at(ea);
      if (!(f0 > 0.) || !std::isfinite(f0)) {
        return std::nullopt;
      }
      double eb = ea - s * len * f0;
      for (int it = 0; it < 50; ++it) {
        double const em = 0.5 * (ea + eb);
        double const f  = dedx_at(em);
        if (!(f > 0.) || !std::isfinite(f) || eb <= mass) {
          return std::nullopt;
        }
        double const next = ea - s * len * f;
        bool const done   = std::abs(next - eb) < 1e-14 * ea;
        eb                = next;
        if (done) {
          break;
        }
      }
      if (eb <= mass) {
        return std::nullopt;
      }
      double const em = 0.5 * (ea + eb);
      double const f  = dedx_at(em);
      if (!(f > 0.) || !std::isfinite(f)) {
        return std::nullopt;
      }
      // Energy after the step: along the motion the fraction z applies at the end
      double const e1 = s > 0 ? z * eb : eb;
      if (e1 <= mass) {
        return std::nullopt;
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
      res.energy_variance = c.continuous(pm, hyp, l, len).variance;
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

  } // namespace

  material_mixture material_step_mixture(const vector_t& par, const sand::material_layer& l,
                                         const particle_hypothesis& hyp, int loss_sign,
                                         const energy_loss_mixture& model) {
    // Same check as propagate(): written with ! so that NaN is rejected too
    if (!(hyp.abs_charge > 0.) || !(hyp.mass >= 0.)) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::material_step: the particle hypothesis needs abs_charge > 0 "
                 "and mass >= 0");
    }
    if (model.empty()) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::material_step_mixture: the energy-loss model is empty");
    }
    for (auto const& c : model) {
      if (!positive_finite(c.weight) || !c.continuous || !positive_finite(c.kept_fraction)
          || !(c.kept_fraction_variance >= 0.) || !std::isfinite(c.kept_fraction_variance)) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::material_step_mixture: an energy-loss component needs a positive weight, "
                   "a continuous loss, a positive kept fraction and a variance >= 0, all finite");
      }
    }
    material_mixture res;
    res.reserve(model.size());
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

    // Energy loss of each component, in place in res; midpoint energies in em_of
    std::vector<double> em_of(model.size(), 0.);
    for (std::size_t k = 0; k < model.size(); ++k) {
      res.push_back({model[k].weight, material_effects{}});
      auto const em = energy_loss_step(par, l, hyp, loss_sign, len, model[k], *res.back().effects);
      if (em) {
        em_of[k] = *em;
      } else {
        res.back().effects.reset();
      }
    }

    // Multiple scattering, the same for all components: at the midpoint energy of the only component that does not
    // stop, or at the mean of the midpoint energies weighted by the weights
    std::size_t alive = 0;
    double w_sum      = 0.;
    double w_em       = 0.;
    double em         = 0.;
    for (std::size_t k = 0; k < model.size(); ++k) {
      if (res[k].effects) {
        ++alive;
        em = em_of[k];
        w_sum += model[k].weight;
        w_em += model[k].weight * em_of[k];
      }
    }
    sym_matrix_t scattering;
    if (alive > 0) {
      if (alive > 1) {
        em = w_em / w_sum;
      }
      double const pm    = std::sqrt(em * em - hyp.mass * hyp.mass);
      double const theta = highland_theta0(pm, hyp, len, l.material.radiation_length);
      scattering         = scattering_noise(theta, tx, ty);
    }

    for (auto& c : res) {
      if (c.effects) {
        double const qq            = c.effects->noise(QOP, QOP);
        c.effects->noise           = scattering;
        c.effects->noise(QOP, QOP) = qq;
      }
    }
    return res;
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

  std::optional<material_effects> material_step(const vector_t& par, const sand::material_layer& l,
                                                const particle_hypothesis& hyp, int loss_sign) {
    double const len = layer_path_length(l, par[TX], par[TY]);
    return reduce_material_mixture(material_step_mixture(par, l, hyp, loss_sign, energy_loss_model(hyp, l, len)));
  }

} // namespace sand::tracker::kalman
