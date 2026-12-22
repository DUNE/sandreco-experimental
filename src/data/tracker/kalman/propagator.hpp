#pragma once

#include <kalman/material.hpp>
#include <kalman/particle.hpp>
#include <kalman/state.hpp>

#include <magnetic_field/magnetic_field.hpp>
#include <material/material_budget.hpp>

#include <common/utils/settings_checks.h>

#include <optional>
#include <string>

/**
 * @file propagator.hpp
 * @brief Runge-Kutta propagation of the track state in z, with the transport Jacobian.
 *
 * Equations of motion with z as independent variable, sigma = sign(p_z), v = (tx, ty, 1), |v| = sqrt(1 + tx^2 + ty^2),
 * kappa = CLHEP::c_light * CLHEP::tesla (field B in T, see state.hpp), c = CLHEP::c_light:
 *
 *   dx/dz  = tx
 *   dy/dz  = ty
 *   dtx/dz = sigma * kappa * (q/p) * |v| * ( tx*ty*Bx - (1 + tx^2)*By + ty*Bz )
 *   dty/dz = sigma * kappa * (q/p) * |v| * ( (1 + ty^2)*Bx - tx*ty*By - tx*Bz )
 *   dqop/dz = 0                                       (no energy loss in the field: see the material overload)
 *   dt/dz  = sigma * |v| * sqrt(1 + (m/|q|)^2 (q/p)^2) / c   (time of flight for the hypothesis m, |q|)
 *
 * with q the charge in units of e. The curvature depends on q/p only and is valid for any charge; the charge enters
 * separately only the time of flight, through 1/beta = sqrt(1 + m^2/p^2) with p = |q| / |q/p|.
 *
 * These six derivatives form the right-hand side phi (f in the code) of dx/dz = phi(x, z), with x the state vector.
 * For a straight track (q/p = 0) the time of flight uses beta = 1 and the particle hypothesis has no effect.
 *
 * The equations are integrated with the classical fourth-order Runge-Kutta scheme; the field is read through a
 * sand::field_probe at the position of each of the four stages, so the scheme is a true RK4 in a non-uniform field
 * too. The Jacobian
 * F = d(state at z1)/d(state at z0) is integrated together with the state with the same stages, using dF/dz = A F
 * with A = dphi/dx. The derivatives of the field with respect to the position are neglected in A, which is exact for
 * a uniform field.
 *
 * The derivation of these equations and of the Jacobian is in docs/kalman/propagation.md, sections "Propagator f"
 * and "Propagation matrix F".
 *
 * A second overload of propagate() crosses the layers given by a sand::material_probe: energy loss and multiple
 * scattering are applied at the centre of each layer (material.hpp; docs/kalman/propagation.md, section "Material
 * effects").
 */

namespace sand::tracker::kalman {

  /**
   * @brief Settings of the Runge-Kutta propagation.
   *
   * No default values: every tunable parameter comes from the configuration (keys `propagator.max_step` and
   * `propagator.max_slope` of the engine). The members start at NaN (not set), which check(const propagator_config&)
   * rejects; code that builds the struct directly sets both members.
   */
  struct propagator_config {
    double max_step{sand::utils::s_nan};  ///< Maximum Runge-Kutta step [mm]
    double max_slope{sand::utils::s_nan}; ///< Propagation fails if |tx| or |ty| exceed this
  };

  /**
   * @brief Check the settings of the propagation: the check of their owner, the engine, on its configuration.
   * @param cfg The settings
   * @return The first problem, naming the key of the engine (propagator.max_step, propagator.max_slope: finite and
   *         positive), or nothing; NaN (not set) is a problem
   */
  std::optional<std::string> check(const propagator_config& cfg);

  /// Output of propagate().
  struct propagation_result {
    state out;             ///< State on the target plane, covariance transported as F C F^T
    matrix_t F;            ///< Transport Jacobian
    double path_length{0}; ///< Length travelled [mm]; not used by the library (the material step takes the path in
                           ///< each layer from its thickness and the slopes)
  };

  namespace detail {

    /**
     * @brief Right-hand side phi (f in the code) and its Jacobian A = dphi/dx for the equations above.
     *
     * See docs/kalman/propagation.md, sections "Propagator f" and "Propagation matrix F".
     * @param s     State vector
     * @param sigma Sign of p_z
     * @param hyp   Particle hypothesis (mass and |q|), used only for the time of flight
     * @param b     Field at the position of s [T]
     * @param f     Output: phi = d(state)/dz
     * @param A     Output: A = dphi/d(state)
     */
    void derivatives(const vector_t& s, int sigma, const particle_hypothesis& hyp, const sand::dir_3d& b, vector_t& f,
                     matrix_t& A);

  } // namespace detail

  /**
   * @brief Propagate a state to the plane z_target.
   * @param in      Input state (its covariance is transported).
   * @param z_target Target plane [mm]. May be upstream or downstream of in.z.
   * @param hyp     Particle hypothesis (mass and |q|, see particle_hypothesis), used only for the time of flight
   *                (no effect for q/p = 0, where beta = 1).
   * @param probe   Field probe, read at each Runge-Kutta stage (field in T at a global position in mm). Not const:
   *                a probe may keep lookup state (see sand::field_probe).
   * @param cfg     Runge-Kutta settings (no default: from the configuration).
   * @return The propagated state and Jacobian, or nothing if the track becomes too steep.
   * @pre cfg passes check(const propagator_config&), max_step and max_slope finite and positive: not checked here, its
   *      owner (the engine) checks it on its configuration
   * @pre hyp.abs_charge > 0 and hyp.mass >= 0 (particle_hypothesis), not checked: hypothesis_from_pdg() of the bridge
   *      guarantees it
   * @throws ufw::exception if the probe is unbound (sand::field_probe::field_at()).
   *
   * The direction of motion is a property of the particle (in.direction) and is not changed by propagating to a
   * plane on the other side: propagating a forward-going track to smaller z simply runs the equations backwards.
   *
   * See docs/kalman/propagation.md, section "Propagator f".
   */
  std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                              sand::field_probe& probe, const propagator_config& cfg);

  /**
   * @brief Propagate a state to the plane z_target through the magnetic field and the material.
   * @param in       Input state (its covariance is transported).
   * @param z_target Target plane [mm]. May be upstream or downstream of in.z.
   * @param hyp      Particle hypothesis (mass and |q|): time of flight, momentum p = |q| / |q/p|, energy loss and
   *                 scattering angle.
   * @param probe    Field probe, as in the field-only propagate().
   * @param material Material probe, queried once for the layers between in.z and z_target, with the position
   *                 (x, y, z), the slopes and the direction of in. Not const: a probe may keep lookup state (see
   *                 sand::material_probe).
   * @param traversed_radiation_lengths Radiation lengths T traversed by the track, for the logarithm of the Highland
   *                 formula [X0], the same for every layer (highland_theta0()): in a fit, the material along the seed
   *                 line from the first to the last site; outside a fit (session::propagate()), the material of this
   *                 propagation, both from sand::material_probe::radiation_lengths().
   * @param cfg      Runge-Kutta settings (no default: from the configuration).
   * @return The propagated state and Jacobian, or nothing if the track becomes too steep or stops in the material.
   * @pre cfg passes check(const propagator_config&), as for the field-only propagate()
   * @throws ufw::exception as the field-only propagate(); std::invalid_argument, before any
   *         computation and whether layers are crossed or not, if hyp.mass is below s_min_heavy_particle_mass
   *         (check_energy_loss_hypothesis(): electrons and positrons until issue 174) or if
   *         traversed_radiation_lengths is negative or not finite (check_traversed_radiation_lengths());
   *         ufw::exception if the material probe is unbound (sand::material_probe::crossed_layers()).
   *
   * For each crossed layer, in order: propagate in the field (field-only propagate()) to the layer centre, apply the
   * energy loss to q/p and add the scattering noise (material_step() with traversed_radiation_lengths); then
   * propagate to z_target. The energy is lost when the propagation goes along the motion and gained when it goes
   * against it (energy_loss_sign()).
   *
   * The covariance is accumulated step by step as C <- F_k C F_k^T + Q_k, so the returned covariance includes the
   * noise. The returned F is the product of all the Jacobians, field and material steps, without noise, as the
   * smoother expects. path_length is the total length in the field. With no layers crossed the result is the one of
   * the field-only propagate(), bit for bit.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                              sand::field_probe& probe, sand::material_probe& material,
                                              double traversed_radiation_lengths, const propagator_config& cfg);

} // namespace sand::tracker::kalman
