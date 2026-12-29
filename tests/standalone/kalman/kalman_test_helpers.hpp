#pragma once

#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/kalman/daf.hpp>

#include <material/material_map.hpp>
#include <material/material_properties.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <array>
#include <cmath>
#include <map>

// Helpers of the standalone tests of the Kalman formulas and of the annealing filter. They take the field, the
// material, the particle, the wire and its calibration as arguments: the tests build all of them by hand, without a
// job.

namespace sand::tracker::kalman::test {

  /// Muon, |q| = 1. Mass: 105.6583755 MeV, Review of Particle Physics (Particle Data Group, 2024). CLHEP has no muon
  /// mass.
  inline sand::particle const mu{13, "mu-", 105.6583755 * CLHEP::MeV, -1., "Lepton"};

  /// Proton, |q| = 1. Mass: CLHEP::proton_mass_c2.
  inline sand::particle const proton{2212, "proton", CLHEP::proton_mass_c2, 1., "Baryon"};

  /// Alpha particle (4He nucleus), |q| = 2. Mass: 3727.3794118 MeV, CODATA 2022 alpha particle mass energy
  /// equivalent (NIST), the value of particle_table/light_nuclei.json. CLHEP has no alpha mass.
  inline sand::particle const alpha{1000020040, "alpha", 3727.3794118 * CLHEP::MeV, 2., "Ion"};

  using wire = sand::geoinfo::tracker_info::wire;

  /**
   * A wire between two ends, of no geometry (no station, no channel). It lives as long as the test program, so that a
   * measurement candidate can point to it; the same ends and radius give the same wire.
   */
  inline const wire& wire_between(const sand::pos_3d& head, const sand::pos_3d& tail, double max_radius = 10.) {
    static std::map<std::array<double, 7>, wire> wires;
    wire& w      = wires[{head.x(), head.y(), head.z(), tail.x(), tail.y(), tail.z(), max_radius}];
    w.head       = head;
    w.tail       = tail;
    w.max_radius = max_radius;
    return w;
  }

  /// Electron, which the material effects reject until issue 174
  inline sand::particle const electron{11, "e-", CLHEP::electron_mass_c2, -1., "Lepton"};

  /// The same particle with unit charge
  inline sand::particle with_unit_charge(sand::particle particle) {
    particle.charge = 1.;
    return particle;
  }

  /**
   * Traversed radiation lengths T [X0] for the logarithm of the Highland formula, in the tests that call a material
   * step or the material propagate_to_plane() directly and do not depend on its value: 0.62 X0, about those of a
   * particle-gun track across the tracker. A fit computes its own (sand::material_model::radiation_lengths()).
   */
  inline double const t_tracker = 0.62;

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

  /// A map without layers: the material of a job without material
  inline sand::material_map const no_material({});

} // namespace sand::tracker::kalman::test
