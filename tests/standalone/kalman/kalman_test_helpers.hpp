#pragma once

#include <kalman/particle.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

// Helpers of the standalone tests of the core of the Kalman library. The core takes the field as a sand::field_probe
// and the particle hypothesis as a value, and depends neither on the geometry nor on the particle table: the tests
// build both by hand. hypothesis_from_pdg() of the engine layer is tested in tests/framework/042_kalman_engine.json.

namespace sand::tracker::kalman::test {

  /// Muon, |q| = 1. Mass: 105.6583755 MeV, Review of Particle Physics (Particle Data Group, 2024). CLHEP has no muon
  /// mass.
  inline particle_hypothesis const mu{105.6583755 * CLHEP::MeV, 1.};

  /// Proton, |q| = 1. Mass: CLHEP::proton_mass_c2.
  inline particle_hypothesis const proton{CLHEP::proton_mass_c2, 1.};

  /// Alpha particle (4He nucleus), |q| = 2. Mass: 3727.3794118 MeV, CODATA 2022 alpha particle mass energy
  /// equivalent (NIST), the value of particle_table/light_nuclei.json. CLHEP has no alpha mass.
  inline particle_hypothesis const alpha{3727.3794118 * CLHEP::MeV, 2.};

  /// A uniform field (Bx, By, Bz) [T] and a probe bound to it. The probe refers to the field, so the two are kept
  /// together; not copyable or movable, since the probe would refer to the field of the source.
  struct uniform_probe {
    sand::uniform_field field;
    sand::field_probe probe;
    uniform_probe(double bx, double by, double bz) : field(sand::dir_3d(bx, by, bz)), probe(field) {}
    uniform_probe(const uniform_probe&)             = delete;
    uniform_probe& operator= (const uniform_probe&) = delete;
  };

} // namespace sand::tracker::kalman::test
