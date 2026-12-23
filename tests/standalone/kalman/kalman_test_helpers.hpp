#pragma once

#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/kalman/particle.hpp>

#include <magnetic_field/magnetic_field.hpp>
#include <material/material_budget.hpp>
#include <material/material_properties.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <utility>
#include <vector>

// Helpers of the standalone tests of the core of the Kalman library. The core takes the field as a sand::field_probe,
// the material as a sand::material_probe and the particle hypothesis as a value, and depends neither on the geometry
// nor on the particle table: the tests build all of them by hand. hypothesis_from_pdg() of the bridge is tested in
// tests/framework/042_kalman_engine.json.

namespace sand::tracker::kalman::test {

  /// Muon, |q| = 1. Mass: 105.6583755 MeV, Review of Particle Physics (Particle Data Group, 2024). CLHEP has no muon
  /// mass.
  inline particle_hypothesis const mu{105.6583755 * CLHEP::MeV, 1.};

  /// Proton, |q| = 1. Mass: CLHEP::proton_mass_c2.
  inline particle_hypothesis const proton{CLHEP::proton_mass_c2, 1.};

  /// Alpha particle (4He nucleus), |q| = 2. Mass: 3727.3794118 MeV, CODATA 2022 alpha particle mass energy
  /// equivalent (NIST), the value of particle_table/light_nuclei.json. CLHEP has no alpha mass.
  inline particle_hypothesis const alpha{3727.3794118 * CLHEP::MeV, 2.};

  /**
   * Traversed radiation lengths T [X0] for the logarithm of the Highland formula, in the tests that call a material
   * step or the material propagate() directly and do not depend on its value: 0.62 X0, about those of a particle-gun
   * track across the tracker. Fits and sessions compute their own (sand::material_probe::radiation_lengths()).
   */
  inline double const t_tracker = 0.62;

  /**
   * Radiation lengths traversed in a propagation outside a fit, as session::propagate() takes them: the material along
   * the straight line of the input state from its plane to z_target.
   */
  inline double segment_radiation_lengths(sand::material_probe& material, const state& in, double z_target) {
    return material.radiation_lengths(sand::pos_3d(in.par[X], in.par[Y], in.z), in.par[TX], in.par[TY], in.direction,
                                      z_target);
  }

  /**
   * Momentum of a state for a particle hypothesis, p = |q| / |q/p| [MeV] (docs/kalman/conventions.md, section
   * "State x and covariance C"). The state must not be straight (q/p != 0).
   */
  inline double momentum_of(const state& s, const particle_hypothesis& hyp) {
    return hyp.abs_charge / std::abs(s.par[QOP]);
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

  /// A uniform field (Bx, By, Bz) [T] and a probe bound to it. The probe refers to the field, so the two are kept
  /// together; not copyable or movable, since the probe would refer to the field of the source.
  struct uniform_probe {
    sand::uniform_field field;
    sand::field_probe probe;
    uniform_probe(double bx, double by, double bz) : field(sand::dir_3d(bx, by, bz)), probe(field) {}
    uniform_probe(const uniform_probe&)             = delete;
    uniform_probe& operator= (const uniform_probe&) = delete;
  };

  /// A fixed list of layers (sand::fixed_material_budget) and a probe bound to it, as a caller keeps them. The probe
  /// refers to the budget, so the two are kept together; not copyable or movable, as uniform_probe.
  struct fixed_material {
    sand::fixed_material_budget budget;
    sand::material_probe probe;
    explicit fixed_material(std::vector<sand::material_layer> layers) : budget(std::move(layers)), probe(budget) {}
    fixed_material(const fixed_material&)             = delete;
    fixed_material& operator= (const fixed_material&) = delete;
  };

} // namespace sand::tracker::kalman::test
