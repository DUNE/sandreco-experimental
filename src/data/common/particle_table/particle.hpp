#pragma once

#include <string>

/**
 * @file particle.hpp
 * @brief The properties of a particle species.
 */

namespace sand {

  /// Properties of one particle species, from sand::particle_table.
  struct particle {
    int pdg{};                  ///< PDG code
    std::string name;           ///< Name, as in TDatabasePDG (e.g. "mu-")
    double mass{};              ///< Mass in CLHEP units (MeV)
    double charge{};            ///< Charge in units of e (ROOT stores it in units of |e|/3)
    std::string particle_class; ///< ROOT's particle class, e.g. "Lepton", "Meson", "Baryon"
  };

  /// Whether a PDG code, with or without sign, is an electron or a positron: the one test of the chain for it.
  inline bool is_electron(int pdg) { return pdg == 11 || pdg == -11; }

} // namespace sand
