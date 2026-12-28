#pragma once

#include <kalman_engine/kalman/daf.hpp>

#include <material/material_map.hpp>
#include <material/material_properties.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>

// Helpers of the standalone tests of the core of the Kalman library. The core takes the field as a
// sand::magnetic_field, the material as a sand::material_model and the particle as a sand::particle, and depends
// neither on the geometry nor on the particle table: the tests build all of them by hand.

namespace sand::tracker::kalman::test {

  /// Muon, |q| = 1. Mass: 105.6583755 MeV, Review of Particle Physics (Particle Data Group, 2024). CLHEP has no muon
  /// mass.
  inline sand::particle const mu{13, "mu-", 105.6583755 * CLHEP::MeV, -1., "Lepton"};

  /// Proton, |q| = 1. Mass: CLHEP::proton_mass_c2.
  inline sand::particle const proton{2212, "proton", CLHEP::proton_mass_c2, 1., "Baryon"};

  /// Alpha particle (4He nucleus), |q| = 2. Mass: 3727.3794118 MeV, CODATA 2022 alpha particle mass energy
  /// equivalent (NIST), the value of particle_table/light_nuclei.json. CLHEP has no alpha mass.
  inline sand::particle const alpha{1000020040, "alpha", 3727.3794118 * CLHEP::MeV, 2., "Ion"};

  /// Electron, which the material effects reject until issue 174
  inline sand::particle const electron{11, "e-", CLHEP::electron_mass_c2, -1., "Lepton"};

  /// The same particle with unit charge
  inline sand::particle with_unit_charge(sand::particle particle) {
    particle.charge = 1.;
    return particle;
  }

  /**
   * Traversed radiation lengths T [X0] for the logarithm of the Highland formula, in the tests that call a material
   * step or the material propagate() directly and do not depend on its value: 0.62 X0, about those of a particle-gun
   * track across the tracker. Fits and sessions compute their own (sand::material_model::radiation_lengths()).
   */
  inline double const t_tracker = 0.62;

  /**
   * Radiation lengths traversed in a propagation outside a fit, as session::propagate() takes them: the material along
   * the straight line of the input state from its plane to z_target.
   */
  inline double segment_radiation_lengths(const sand::material_model& material, const state& in, double z_target) {
    return material.radiation_lengths(in.position(), direction_of_motion(in), z_target);
  }

  /**
   * Momentum of the state of a particle, p = |q| / |q/p| [MeV] (docs/kalman/conventions.md, section
   * "State x and covariance C"). The state must not be straight (q/p != 0).
   */
  inline double momentum_of(const state& s, const sand::particle& particle) {
    return std::abs(particle.charge) / std::abs(s.par[state::QOP]);
  }

  /**
   * The settings of the deterministic annealing filter used by the tests, written in full: daf_config has no default
   * values. Schedule 81, 81, 9, 4, 1, 1; chi2 cut 9 (3 sigma); at most 10 extra passes at T = 1; convergence when no
   * weight changes by 0.001; minimum weight 0.001; variance annealing; equal initial weights; seed covariance times
   * 1e4 in the final pass.
   */
  inline daf_config standard_daf() {
    daf_config d;
    d.temperatures          = {81., 81., 9., 4., 1., 1.};
    d.chi2_cut              = 9.;
    d.max_iterations        = 10;
    d.convergence_threshold = 1e-3;
    d.min_weight            = 1e-3;
    d.anneal_variance       = true;
    d.initial_weights       = daf_initial_weights::equal;
    d.final_prior_scale     = 1e4;
    return d;
  }

  /// The material of a job without material
  inline sand::material_map const no_material({});

} // namespace sand::tracker::kalman::test
