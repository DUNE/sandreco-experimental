#pragma once

#include "energy_loss.hpp"
#include "multiple_scattering.hpp"

#include <tracker/state.h>

#include <material/material_properties.hpp>
#include <particle_table/particle.hpp>

#include <optional>

/**
 * @file material_step.hpp
 * @brief The effect of a thin layer of material on the state: energy loss (energy_loss.hpp), its fluctuations and
 * multiple scattering (multiple_scattering.hpp).
 *
 * The material is a sequence of thin slabs perpendicular to z, sand::material_layer. See docs/kalman/propagation.md,
 * section "Material effects".
 */

namespace sand::tracker::kalman {

  /**
   * @brief Path length of a straight track through a layer.
   * @param l      The layer
   * @param tx, ty Slopes of the track
   * @return L = thickness * sqrt(1 + tx^2 + ty^2) [mm]
   */
  double layer_path_length(const sand::material_layer& l, double tx, double ty);

  namespace detail {
    /**
     * @brief Energy after a layer, or nothing if the particle stops in it.
     *
     * The energy solves the implicit midpoint equation of material_step(), by fixed-point iteration with a given
     * maximum number of iterations. The material step uses 200; a function in detail, so that the tests reach the
     * formula and its limit (rule 10 of docs/tracker/architecture.md: the numerical formulas of the Kalman core keep
     * tests of their own).
     *
     * The iteration starts from the explicit step E0 - loss_sign * length * dE/dx(E0) and stops when two successive
     * iterates differ by less than 1e-14 E0. It converges when the contraction factor length |f'| / 2 at the solution
     * is below 1 (f' = d(dE/dx)/dE): in a few iterations in thin layers, more slowly near the end of the range, where
     * the explicit start overshoots. See docs/kalman/propagation.md, section "Material effects".
     *
     * @param energy_before  Energy before the layer [MeV]
     * @param particle       Particle, charged and not an electron: the material step checks the latter
     * @param layer          The layer
     * @param length         Path length in the material [mm]
     * @param loss_sign      +1 to lose energy, -1 to gain it (see energy_loss_sign())
     * @param max_iterations Maximum number of iterations
     * @return The energy E1 that solves E1 = E0 - loss_sign * length * dE/dx(Em), Em = (E0 + E1) / 2, dE/dx being
     *         bethe_bloch(), if the iteration converged; std::nullopt if dE/dx is not positive and finite or the energy
     *         falls to the mass (the particle stops), or if the iteration does not converge within max_iterations
     *         (logged with UFW_DEBUG). The material step treats both as a particle that stops: no result.
     */
    std::optional<double> energy_after_layer(double energy_before, const sand::particle& particle,
                                             const sand::material_layer& layer, double length, int loss_sign,
                                             int max_iterations);
  } // namespace detail

  /// Effect of a layer on the state: output of material_step().
  struct material_effects {
    state::vector_t par;       ///< State parameters after the layer (only q/p changes)
    state::matrix_t F;         ///< Jacobian d(par out)/d(par in): identity except the q/p row
    state::sym_matrix_t noise; ///< Process noise Q: multiple scattering on the slopes, energy-loss fluctuations on q/p
  };

  /**
   * @brief Effect of one thin layer on the state: energy loss on q/p, its fluctuations as noise on q/p and multiple
   * scattering noise on the slopes.
   * @param par       State parameters at the layer
   * @param layer     The layer
   * @param particle  Particle: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @param traversed_radiation_lengths Radiation lengths T traversed by the track, for the logarithm of the Highland
   *                  formula [X0] (see highland_theta0())
   * @return The new parameters, Jacobian and noise, or nothing if the particle stops in the layer or the implicit
   *         midpoint iteration does not converge (detail::energy_after_layer()).
   * @pre particle is charged, not checked
   * @throws std::invalid_argument for an electron or a positron (reject_electron()); if
   *         traversed_radiation_lengths is negative or not finite (check_traversed_radiation_lengths()).
   *
   * The energy after the layer solves E1 = E0 - loss_sign * L * dE/dx(Em) with Em = (E0 + E1) / 2 (implicit midpoint),
   * dE/dx being bethe_bloch(). The scheme is symmetric: losing and then gaining the energy in the same layer returns
   * the initial energy to the precision of the iteration, so a forward and a backward propagation are exact inverses.
   * The new q/p is sign(q) |q| / p1. A track with q/p = 0 (infinite momentum) is left unchanged and gets no noise.
   *
   * The energy-loss fluctuations add to the noise Q(q/p, q/p) = (d(q/p)/dE)^2 var(E), with var(E) =
   * bohr_energy_variance() and d(q/p)/dE = -q E / p^3, both at the midpoint Em. The multiple scattering is
   * highland_theta0() at the midpoint momentum, with the logarithm on the radiation lengths traversed by the track.
   * Since the midpoint and T are the same for the two directions, a forward and a backward step through the layer add
   * the same noise.
   *
   * The q/p row of the Jacobian is analytic given dE/dx and its derivative with respect to the energy, which is
   * taken by central differences:
   *   dE1/dE0 = (1 - s L f'/2) / (1 + s L f'/2),  dE1/dL = -s f / (1 + s L f'/2),  f = dE/dx(Em), f' = df/dE,
   * then d(q/p)/dE = -q E / p^3 (q signed, so |q| cancels in d(q/p)_1/d(q/p)_0) and dL/dtx = thickness * tx / N.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<material_effects> material_step(const state::vector_t& par, const sand::material_layer& layer,
                                                const sand::particle& particle, int loss_sign,
                                                double traversed_radiation_lengths);

} // namespace sand::tracker::kalman
