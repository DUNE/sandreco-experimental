#pragma once

#include "energy_loss.hpp"
#include "multiple_scattering.hpp"

#include <tracker/state.h>

#include <material/material_properties.hpp>
#include <particle_table/particle.hpp>

#include <boost/container/static_vector.hpp>

#include <cstddef>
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
     * @brief Energy after a layer from the ionisation alone: the implicit midpoint equation of material_step_mixture(),
     *        solved by fixed-point iteration with a given maximum number of iterations. The material step uses 200;
     *        a function in detail, so that the tests reach the formula and its limit (rule 10 of
     *        docs/tracker/architecture.md: the numerical formulas of the Kalman core keep tests of their own).
     *
     * The iteration starts from the explicit step E0 - loss_sign * length * dE/dx(E0) and stops when two successive
     * iterates differ by less than 1e-14 E0. It converges when the contraction factor length |f'| / 2 at the solution
     * is below 1 (f' = d(dE/dx)/dE): in a few iterations in thin layers, more slowly near the end of the range, where
     * the explicit start overshoots. See docs/kalman/propagation.md, section "Material effects".
     *
     * @param energy         Energy before the layer [MeV]
     * @param particle Particle, charged and not an electron: the material step checks the latter
     * @param l              The layer
     * @param length         Path length in the material [mm]
     * @param loss_sign      +1 to lose energy, -1 to gain it (see energy_loss_sign())
     * @param max_iterations Maximum number of iterations
     * @return The energy E1 that solves E1 = E0 - loss_sign * length * dE/dx(Em), Em = (E0 + E1) / 2, dE/dx being
     *         bethe_bloch(), if the iteration converged; std::nullopt if dE/dx is not positive and finite or the energy
     *         falls to the mass (the particle stops), or if the iteration does not converge within max_iterations
     *         (logged with UFW_DEBUG). The material step treats both as a particle that stops: no result.
     */
    std::optional<double> midpoint_iteration(double energy, const sand::particle& particle,
                                             const sand::material_layer& l, double length, double loss_sign,
                                             int max_iterations);
  } // namespace detail

  /// Effect of a layer on the state: output of material_step(), and of each component of material_step_mixture().
  struct material_effects {
    state::vector_t par;       ///< State parameters after the layer (only q/p changes)
    state::matrix_t F;         ///< Jacobian d(par out)/d(par in): identity except the q/p row
    state::sym_matrix_t noise; ///< Process noise Q: multiple scattering on the slopes, energy-loss fluctuations on q/p
    double energy_change{0};   ///< E_out - E_in [MeV], negative for a loss
    /// Variance of the energy loss in the layer [MeV^2]: bohr_energy_variance() at Em, plus Ec^2 var(z) for a component
    /// with a kept fraction; the variance of the mixture after reduce_material_mixture()
    double energy_variance{0};
  };

  /// One component of the effect of a layer: its weight and its effect, or nothing if the particle stops in the layer.
  struct material_component {
    double weight;                           ///< Weight of the energy-loss component; positive and finite
    std::optional<material_effects> effects; ///< Effect on the state; nothing if the component stops in the layer
  };

  /// Effect of a layer as a mixture: one material_component for each component of the energy-loss model.
  using material_mixture = boost::container::static_vector<material_component, max_energy_loss_components>;

  /**
   * @brief Throws std::length_error, through UFW_EXCEPT: a mixture of capacity `capacity` is full.
   * @param capacity Capacity of the mixture
   * @throws std::length_error always
   */
  [[noreturn]] void mixture_capacity_exceeded(std::size_t capacity);

  /**
   * @brief Appends a component to a mixture (energy_loss_mixture or material_mixture), checking its capacity.
   * @param mixture   The mixture
   * @param component The component
   * @throws std::length_error if the mixture already has max_energy_loss_components components
   */
  template <class Mixture>
  void add_component(Mixture& mixture, const typename Mixture::value_type& component) {
    if (mixture.size() == mixture.capacity()) {
      mixture_capacity_exceeded(mixture.capacity());
    }
    mixture.push_back(component);
  }

  /**
   * @brief Effect of one thin layer on the state, for each component of an energy-loss model: energy loss on q/p,
   * its fluctuations as noise on q/p and multiple scattering noise on the slopes.
   * @param par       State parameters at the layer
   * @param l         The layer
   * @param particle Particle: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @param model     Energy-loss model of the path through the layer at the slopes of par, normally
   *                  energy_loss_model(particle, l, layer_path_length(l, par[TX], par[TY]))
   * @param traversed_radiation_lengths Radiation lengths T traversed by the track, for the logarithm of the Highland
   *                  formula [X0] (see highland_theta0())
   * @return One component for each component of the model, in the same order and with the same weight; the effects
   *         of a component are nothing if the particle stops in the layer with that component, or if the implicit
   *         midpoint iteration does not converge for it (detail::midpoint_iteration()).
   * @pre particle is charged, not checked
   * @throws std::invalid_argument for an electron or a positron (reject_electron()); if
   *         the model is empty, or
   *         one of its components has a weight that is not positive and finite, a kept fraction that is not positive
   *         and finite or a negative or not finite variance of it; if traversed_radiation_lengths is negative or
   *         not finite (check_traversed_radiation_lengths()).
   *
   * For each component, the energy after the continuous part solves E1 = E0 - loss_sign * L * dE/dx(Em) with
   * Em = (E0 + E1) / 2 (implicit midpoint, detail::midpoint_iteration()), dE/dx being bethe_bloch(). The scheme is
   * symmetric: losing and then gaining the energy in the same layer returns the initial energy to the precision of the
   * iteration, so a forward and a backward propagation are exact inverses. The kept fraction z multiplies the energy
   * after the continuous part along the motion (loss_sign = +1); against the motion the energy is first divided by z,
   * so that the inverse property holds for it too. The new q/p is sign(q) |q| / p1. A track with q/p = 0 (infinite
   * momentum) is left unchanged and gets no noise.
   *
   * The energy-loss fluctuations add to the noise Q(q/p, q/p) = (d(q/p)/dE)^2 var(E), with var(E) =
   * bohr_energy_variance() and d(q/p)/dE = -q E / p^3, both at the midpoint Em. Since Em is the same for the two
   * directions, a forward and a backward step through the layer add the same noise, whatever loss_sign. The variance of
   * z adds (d(q/p)/dE)^2 Ec^2 var(z) at the output energy, Ec being the energy to which z applies, propagated through
   * the continuous part against the motion.
   *
   * Multiple scattering is the same for all components: the Highland angle at the mean midpoint momentum of the
   * components that do not stop, weighted by their weights (for one component, its own midpoint momentum), with the
   * logarithm on the radiation lengths traversed by the track, highland_theta0(pm, particle, L, X0,
   * traversed_radiation_lengths). Since the midpoint and T are the same for the two directions, a forward and a
   * backward step through the layer add the same scattering noise.
   *
   * The q/p row of the Jacobian is analytic given dE/dx and its derivative with respect to the energy, which is
   * taken by central differences:
   *   dE1/dE0 = (1 - s L f'/2) / (1 + s L f'/2),  dE1/dL = -s f / (1 + s L f'/2),  f = dE/dx(Em), f' = df/dE,
   * multiplied by z (along the motion) or divided by z (against it, dE1/dE0 only), then d(q/p)/dE = -q E / p^3 (q
   * signed, so |q| cancels in d(q/p)_1/d(q/p)_0) and dL/dtx = thickness * tx / N.
   *
   * See docs/kalman/propagation.md, sections "Material effects" and "Mixture of energy-loss components".
   */
  material_mixture material_step_mixture(const state::vector_t& par, const sand::material_layer& l,
                                         const sand::particle& particle, int loss_sign,
                                         const energy_loss_mixture& model, double traversed_radiation_lengths);

  /**
   * @brief Reduction of a mixture of material effects to one, by moment matching.
   * @param mixture Effects of the components
   * @return The effects of the only component that does not stop, unchanged (no arithmetic), if there is one; the
   *         reduced effects if several do not stop; nothing if all stop.
   * @throws std::invalid_argument if the mixture is empty, if a weight is not positive and finite, or if the
   *         components that do not stop differ in a parameter other than q/p
   *
   * The components that stop are dropped and the weights w_k of the others are renormalised to sum to 1. Then
   *   q/p             = sum w_k (q/p)_k                     (the other parameters are the same for all)
   *   noise           = sum w_k Q_k + sum w_k ((q/p)_k - q/p)^2 on the (q/p, q/p) element
   *   F               = sum w_k F_k
   *   energy_change   = sum w_k dE_k
   *   energy_variance = sum w_k var_k + sum w_k (dE_k - energy_change)^2
   * The mean and covariance of q/p are those of the mixture. The mean Jacobian is exact for one component and the
   * standard approximation otherwise: the derivative of the mean is not the mean of the derivatives when the weights
   * depend on the state.
   *
   * See docs/kalman/propagation.md, section "Mixture of energy-loss components".
   */
  std::optional<material_effects> reduce_material_mixture(const material_mixture& mixture);

  /**
   * @brief Effect of one thin layer on the state, reduced to one Gaussian: the material effect of the propagator.
   * @param par       State parameters at the layer
   * @param l         The layer
   * @param particle Particle: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @param traversed_radiation_lengths Radiation lengths T traversed by the track, for the logarithm of the Highland
   *                  formula [X0] (see highland_theta0())
   * @return reduce_material_mixture() of material_step_mixture() with energy_loss_model(particle, l, L), L =
   *         layer_path_length(l, par[TX], par[TY]): the new parameters, Jacobian and noise, or nothing if the particle
   *         stops in the layer or the implicit midpoint iteration does not converge. With one component (every
   *         particle supported today) they are those of that component.
   * @pre particle is charged, not checked
   * @throws std::invalid_argument for an electron or a positron (reject_electron()); if
   *         traversed_radiation_lengths is negative or not finite (check_traversed_radiation_lengths()).
   *
   * See material_step_mixture() for the step and docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<material_effects> material_step(const state::vector_t& par, const sand::material_layer& l,
                                                const sand::particle& particle, int loss_sign,
                                                double traversed_radiation_lengths);

} // namespace sand::tracker::kalman
