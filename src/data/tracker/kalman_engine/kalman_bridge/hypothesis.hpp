#pragma once

#include <kalman_engine/kalman/particle.hpp>

#include <particle_table/particle_table.hpp>

/**
 * @file hypothesis.hpp
 * @brief Particle hypothesis of a species, from sand::particle_table. Part of the bridge
 *        (kalman_bridge/ of sand_tracker_kalman_engine): the core of the library takes the hypothesis as a value.
 */

namespace sand::tracker::kalman {

  /**
   * @brief Whether a PDG code is an electron or a positron, |pdg| = 11: the one test of the chain for "this is an
   *        electron". Electrons and positrons are not a fit hypothesis until their energy-loss model exists (issue
   *        174), and the validation reports them apart.
   * @param pdg PDG code, with or without sign
   */
  bool is_electron(int pdg);

  /**
   * @brief Particle hypothesis of a species, from the particle table of the job.
   *
   * The mass is particle_table::mass() (CLHEP units: MeV) and the absolute charge is the absolute value of
   * particle_table::charge() (units of e). The table is built once per job and never modified, so the function needs
   * no cache and no lock.
   *
   * ROOT's table, which sand::particle_table copies, has no nuclei: the light nuclei (deuteron, triton, He3, alpha)
   * are found only if the job loads the extra table `particle_table/light_nuclei.json` (key `extra_table` of
   * sand::particle_table).
   *
   * In a process: `hypothesis_from_pdg(instance<sand::particle_table>(), 13)`.
   *
   * See docs/kalman/conventions.md, section "State x and covariance C", paragraph "Particle hypothesis".
   *
   * @param table Particle table of the job
   * @param pdg   PDG code; the sign is irrelevant for mass and |q|, but is passed to the table as given
   * @return Mass [MeV] and |q| [e]
   * @throws std::invalid_argument if is_electron(pdg): electrons and positrons are not supported until their
   *         energy-loss model exists (issue 174; the core rejects them by mass too, see s_min_heavy_particle_mass in
   *         material.hpp); if the code is not in the table, if the particle is neutral (the fit needs a charged
   *         track), or if the table gives a negative or NaN mass
   */
  particle_hypothesis hypothesis_from_pdg(const sand::particle_table& table, int pdg);

} // namespace sand::tracker::kalman
