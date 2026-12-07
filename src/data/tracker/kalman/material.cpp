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

  energy_loss energy_loss_in_layer(double p, const particle_hypothesis& hyp, const sand::material_layer& l,
                                   double length) {
    return {bethe_bloch(p, hyp, l), bohr_energy_variance(p, hyp, l, length)};
  }

  int energy_loss_sign(int direction, double z_from, double z_to) {
    int const dz = z_to >= z_from ? +1 : -1;
    return dz == direction ? +1 : -1;
  }

  std::optional<material_effects> material_step(const vector_t& par, const sand::material_layer& l,
                                                const particle_hypothesis& hyp, int loss_sign) {
    // Same check as propagate(): written with ! so that NaN is rejected too
    if (!(hyp.abs_charge > 0.) || !(hyp.mass >= 0.)) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::material_step: the particle hypothesis needs abs_charge > 0 "
                 "and mass >= 0");
    }
    material_effects res;
    res.par           = par;
    res.F             = ROOT::Math::SMatrixIdentity();
    double const qop0 = par[QOP];
    double const tx   = par[TX];
    double const ty   = par[TY];
    double const len  = layer_path_length(l, tx, ty);
    double const s    = loss_sign;
    double const mass = hyp.mass;
    if (qop0 == 0. || len <= 0.) {
      return res;
    }
    double const q  = qop0 > 0 ? hyp.abs_charge : -hyp.abs_charge; // signed charge [e]
    double const p0 = hyp.abs_charge / std::abs(qop0);             // p = |q| / |q/p|
    double const e0 = std::sqrt(p0 * p0 + mass * mass);

    auto dedx_at = [&](double e) -> double {
      if (e <= mass) {
        return -1.;
      }
      return energy_loss_in_layer(std::sqrt(e * e - mass * mass), hyp, l, len).rate;
    };

    // Implicit midpoint by fixed-point iteration: the contraction factor L f'/2 is tiny for thin layers.
    double f0 = dedx_at(e0);
    if (!(f0 > 0.) || !std::isfinite(f0)) {
      return std::nullopt;
    }
    double e1 = e0 - s * len * f0;
    for (int it = 0; it < 50; ++it) {
      double const em = 0.5 * (e0 + e1);
      double const f  = dedx_at(em);
      if (!(f > 0.) || !std::isfinite(f) || e1 <= mass) {
        return std::nullopt;
      }
      double const next = e0 - s * len * f;
      bool const done   = std::abs(next - e1) < 1e-14 * e0;
      e1                = next;
      if (done) {
        break;
      }
    }
    if (e1 <= mass) {
      return std::nullopt;
    }
    double const em = 0.5 * (e0 + e1);
    double const f  = dedx_at(em);
    if (!(f > 0.) || !std::isfinite(f)) {
      return std::nullopt;
    }
    double const p1 = std::sqrt(e1 * e1 - mass * mass);

    // df/dE by central differences, step relative to the kinetic energy at the midpoint
    double const h  = 1e-4 * (em - mass);
    double const fp = (dedx_at(em + h) - dedx_at(em - h)) / (2. * h);

    double const den     = 1. + 0.5 * s * len * fp;
    double const de1_de0 = (1. - 0.5 * s * len * fp) / den;
    double const de1_dl  = -s * f / den;
    double const dq1_de1 = -q * e1 / (p1 * p1 * p1);
    double const n       = std::sqrt(1. + tx * tx + ty * ty);

    res.par[QOP]      = q / p1;
    res.F(QOP, QOP)   = (e1 * p0 * p0 * p0) / (e0 * p1 * p1 * p1) * de1_de0;
    res.F(QOP, TX)    = dq1_de1 * de1_dl * l.thickness * tx / n;
    res.F(QOP, TY)    = dq1_de1 * de1_dl * l.thickness * ty / n;
    res.energy_change = e1 - e0;

    double const pm    = std::sqrt(em * em - mass * mass);
    double const theta = highland_theta0(pm, hyp, len, l.material.radiation_length);
    res.noise          = scattering_noise(theta, tx, ty);

    // Energy-loss fluctuations at the midpoint, the same in both directions: var(q/p) = (d(q/p)/dE)^2 var(E)
    double const dq_de  = -q * em / (pm * pm * pm);
    res.energy_variance = energy_loss_in_layer(pm, hyp, l, len).variance;
    res.noise(QOP, QOP) = dq_de * dq_de * res.energy_variance;
    return res;
  }

} // namespace sand::tracker::kalman
