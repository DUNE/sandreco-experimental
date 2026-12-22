#pragma once

/**
 * @file particle.hpp
 * @brief Particle hypothesis of the track fit: mass and absolute charge.
 *
 * The core of the library takes the particle hypothesis as a value (propagate(), session::propagate(), momentum())
 * and does not know where it comes from. In a job, the bridge gets it from the particle table by PDG code with
 * hypothesis_from_pdg(const sand::particle_table&, int) (kalman_bridge/hypothesis.hpp). See docs/kalman/conventions.md,
 * section "State x and covariance C", paragraph "Particle hypothesis".
 */

namespace sand::tracker::kalman {

  /**
   * @brief Particle hypothesis of a track: mass and absolute charge.
   *
   * The state carries q/p, with q the signed charge in units of e (state.hpp). The curvature depends on q/p only, so it
   * is valid for any charge; the hypothesis is needed where p and m enter separately: the time of flight
   * (1/beta = sqrt(1 + (m/|q|)^2 (q/p)^2)), the momentum p = |q| / |q/p| (momentum()) and the material effects,
   * where |q| also enters the Highland angle and the Bethe-Bloch energy loss (material.hpp).
   *
   * No default values, as for the other structs of the library: code that builds it directly sets both members, or
   * gets it from hypothesis_from_pdg() of the bridge, which checks both. Precondition of every function of the
   * library that takes it: abs_charge > 0 and mass >= 0, not checked again.
   */
  struct particle_hypothesis {
    double mass;       ///< Mass [MeV]; zero or positive
    double abs_charge; ///< Absolute charge |q| [units of e]; positive (1 for e, mu, pi, K, p; 2 for an alpha)
  };

} // namespace sand::tracker::kalman
