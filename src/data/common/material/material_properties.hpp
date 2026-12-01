#pragma once

#include <string>

/**
 * @file material_properties.hpp
 * @brief Properties of a material for the energy loss and the multiple scattering of charged particles
 *        (sand::material_properties, sand::density_effect), and a thin slab of material perpendicular to z
 *        (sand::material_layer).
 *
 * Units are those of sandreco (CLHEP: mm, MeV), with two exceptions: the density in g/cm3 and <Z/A> in mol/g, the
 * units of the PDG tables of atomic and nuclear properties, because their CLHEP internal values are not readable
 * numbers (CLHEP::g is about 6.2e21 in MeV ns2/mm2). Only their product enters the Bethe-Bloch formula, where the mass
 * unit cancels.
 *
 * See src/data/common/material/README.md.
 */

namespace sand {

  /**
   * @brief Sternheimer parameters of the density effect correction delta of the Bethe-Bloch formula (Sternheimer,
   * Berger and Seltzer, Atomic Data and Nuclear Data Tables 30 (1984) 261).
   *
   * With X = log10(beta gamma):
   *  - X >= x1      : delta = 2 ln(10) X - c_bar
   *  - x0 <= X < x1 : delta = 2 ln(10) X - c_bar + a (x1 - X)^k
   *  - X < x0       : delta = delta0 10^(2 (X - x0))   (zero for insulators, delta0 = 0)
   *
   * All zero (density_effect{}) means no density effect correction: c_bar is non-zero for every material described
   * by the parametrisation, so enabled() tests it. This is an explicit choice of whoever builds the properties, not a
   * fallback: without the correction dE/dx is overestimated at high momentum.
   *
   * The values are the same as those of Geant4 (G4IonisParamMat): a = GetAdensity(), k = GetMdensity(),
   * x0 = GetX0density(), x1 = GetX1density(), c_bar = GetCdensity(), delta0 = GetD0density().
   */
  struct density_effect {
    double a{0};      ///< Parameter a
    double k{0};      ///< Exponent k (m_s in the PDG tables, m in Geant4)
    double x0{0};     ///< Lower limit x0 of X = log10(beta gamma)
    double x1{0};     ///< Upper limit x1 of X = log10(beta gamma)
    double c_bar{0};  ///< Parameter C-bar; zero disables the correction
    double delta0{0}; ///< Value of delta at x0 for conductors, zero for insulators

    /// Whether the parameters describe a correction (c_bar is non-zero for every material of the parametrisation)
    bool enabled() const { return c_bar != 0.; }
  };

  /**
   * @brief Properties of a homogeneous material for the energy loss and the multiple scattering of charged
   * particles.
   *
   * density and z_over_a are in g/cm3 and mol/g (see the file description). The numbers are zero-initialised, as the
   * layers of the tracker Kalman filter were before this type: code that builds the properties by hand sets every
   * member, and sand::material_table fills them from the geometry and Geant4.
   */
  struct material_properties {
    std::string name;           ///< Name of the material (in the geometry, for sand::material_table)
    double density{0};          ///< Density rho [g/cm3] (PDG unit, see above)
    double radiation_length{0}; ///< Radiation length X0 [mm]
    double z_over_a{0};         ///< Ratio <Z/A> [mol/g] (PDG unit, see above)
    double mean_excitation{0};  ///< Mean excitation energy I [MeV]
    density_effect sternheimer; ///< Density effect parameters; density_effect{} for no correction
  };

  /**
   * @brief A thin slab of homogeneous material, perpendicular to the z axis.
   *
   * The slab is crossed by a track at its centre z (thin scatterer). Positions in mm in the global frame of the
   * geometry.
   */
  struct material_layer {
    double z{0};                  ///< Centre of the slab [mm]
    double thickness{0};          ///< Extent along z [mm]
    material_properties material; ///< The material of the slab
  };

} // namespace sand
