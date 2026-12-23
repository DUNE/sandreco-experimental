#pragma once

#include <vector>

/**
 * @file energy_loss.hpp
 * @brief The energy a true particle loses along its motion: the fraction of its energy lost between two points, and
 *        the fraction radiated in photons between two times.
 *
 * A file of the module sand::tracker::tracker_validation, its only user (rule 1 of docs/tracker/architecture.md):
 * quantities of the true particle, from its true momenta and its photon daughters, for the electrons
 * (docs/tracker/validation.md, section "Electrons"). Checked by the standalone test tracker_validation. For validation
 * only, as the Monte Carlo truth.
 */

namespace sand::tracker::mc_truth {

  /**
   * @brief Fraction of the energy of a particle lost between two points of its motion: (E_a - E_b) / E_a, with
   *        E = sqrt(p^2 + m^2).
   * @param p_a, p_b |p| at the two points [MeV]
   * @param mass     Mass of the particle [MeV]
   */
  double energy_loss_fraction(double p_a, double p_b, double mass);

  /// A photon emitted by a particle: the start of its trajectory
  struct emitted_photon {
    double time;   ///< Time of emission [ns]
    double energy; ///< Energy [MeV]
  };

  /**
   * @brief Fraction of the energy of a particle radiated in photons between two times of its motion.
   *
   * The sum of the energies of the photons emitted in [t_a, t_b] with energy at least threshold, over energy_a. With
   * edep-sim the photon daughters of a particle are complete above its gamma threshold only (10 MeV by default):
   * below it a photon is kept only if one of its descendants left a recorded deposit (docs/tracker/validation.md,
   * section "Electrons").
   *
   * @param photons   Photon daughters of the particle
   * @param t_a, t_b  Time window [ns], t_a <= t_b
   * @param threshold Least energy of a photon that counts [MeV]
   * @param energy_a  Energy of the particle at t_a [MeV]
   * @return The fraction; NaN if energy_a is not positive or a bound is NaN
   */
  double radiated_fraction(const std::vector<emitted_photon>& photons, double t_a, double t_b, double threshold,
                           double energy_a);

} // namespace sand::tracker::mc_truth
