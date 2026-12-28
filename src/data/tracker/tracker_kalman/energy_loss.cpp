#include "energy_loss.hpp"

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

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

  double bethe_bloch(double p, const sand::particle& particle, const sand::material_layer& l) {
    double const me    = CLHEP::electron_mass_c2;
    double const mass  = particle.mass;
    double const z2    = std::abs(particle.charge) * std::abs(particle.charge);
    double const e     = std::sqrt(p * p + mass * mass);
    double const beta2 = p * p / (e * e);
    double const bg2   = p * p / (mass * mass);
    double const tmax  = max_energy_transfer(p, particle);
    double const arg   = 2. * me * bg2 * tmax / (l.material.mean_excitation * l.material.mean_excitation);
    double const delta = density_effect_delta(p / mass, l.material.sternheimer);
    // K [MeV mm2/mol] * Z/A [mol/g] * rho [g/cm3] is in MeV mm2/cm3: dividing by CLHEP::cm3 (mm3 per cm3) gives MeV/mm.
    double const k_rho = s_bethe_k * l.material.z_over_a * l.material.density / CLHEP::cm3;
    return k_rho * z2 / beta2 * (0.5 * std::log(arg) - beta2 - 0.5 * delta);
  }

  double max_energy_transfer(double p, const sand::particle& particle) {
    double const me    = CLHEP::electron_mass_c2;
    double const mass  = particle.mass;
    double const e     = std::sqrt(p * p + mass * mass);
    double const bg2   = p * p / (mass * mass);
    double const gamma = e / mass;
    double const r     = me / mass;
    return 2. * me * bg2 / (1. + 2. * gamma * r + r * r);
  }

  double landau_xi(double p, const sand::particle& particle, const sand::material_layer& l, double length) {
    if (!(length > 0.)) {
      return 0.;
    }
    double const beta2 = p * p / (p * p + particle.mass * particle.mass);
    // As in bethe_bloch(): K Z/A rho / CLHEP::cm3 is in MeV/mm
    double const k_rho = s_bethe_k * l.material.z_over_a * l.material.density / CLHEP::cm3;
    return 0.5 * k_rho * std::abs(particle.charge) * std::abs(particle.charge) * length / beta2;
  }

  double bohr_energy_variance(double p, const sand::particle& particle, const sand::material_layer& l, double length) {
    double const beta2 = p * p / (p * p + particle.mass * particle.mass);
    return landau_xi(p, particle, l, length) * max_energy_transfer(p, particle) * (1. - 0.5 * beta2);
  }

  void reject_electron(const sand::particle& particle, const char* caller) {
    if (is_electron(particle.pdg)) {
      UFW_EXCEPT(
          std::invalid_argument,
          fmt::format("{}: electrons and positrons (PDG code {}) are not supported until their energy-loss model "
                      "exists (issue 174)",
                      caller, particle.pdg));
    }
  }

  energy_loss_mixture energy_loss_model(const sand::particle& particle, const sand::material_layer&, double) {
    reject_electron(particle, "sand::tracker::kalman::energy_loss_model");
    // Ionisation, the only process today: one component. Issue 174 returns the Bethe-Heitler mixture for e+-.
    return {energy_loss_component{1.}};
  }

  int energy_loss_sign(z_direction motion, double z_from, double z_to) {
    int const dz = z_to >= z_from ? +1 : -1;
    return dz == sign(motion) ? +1 : -1;
  }

} // namespace sand::tracker::kalman
