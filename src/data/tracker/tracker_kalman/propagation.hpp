#pragma once

#include "material_step.hpp"

#include <tracker/state.h>

#include <particle_table/particle.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <material/material_model.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <optional>

/**
 * @file propagation.hpp
 * @brief Runge-Kutta propagation of the track state in z, with the transport Jacobian.
 *
 * Units used throughout sand::tracker::kalman:
 *  - lengths in mm, times in ns, momenta and masses in MeV: the CLHEP internal units, so values from CLHEP (for
 *    example CLHEP::c_light in mm/ns) can be used directly;
 *  - magnetic field in T, as a plain number: as given by sand::magnetic_field, in the "field_model" key of
 *    sand::geoinfo and in the values of the GDML. It is not converted to CLHEP internal units (where 1 T = CLHEP::tesla
 *    = 0.001).
 *
 * Physical constants come from CLHEP (Geant4/CLHEP/Units/PhysicalConstants.h and SystemOfUnits.h), with qualified
 * names; masses and charges are those of a sand::particle. The curvature constant is not written as a number: it is
 * derived as
 *
 *   kappa = CLHEP::c_light * CLHEP::tesla = 0.299792458 MeV / (mm T)
 *
 * so that p [MeV] = kappa * |q| * B [T] * R [mm], q in units of e. See docs/kalman/conventions.md,
 * section "Units, frame and field".
 *
 * Equations of motion with z as independent variable, sigma = sign(p_z), v = (tx, ty, 1), |v| = sqrt(1 + tx^2 + ty^2),
 * kappa = CLHEP::c_light * CLHEP::tesla (field B in T, see above), c = CLHEP::c_light:
 *
 *   dx/dz  = tx
 *   dy/dz  = ty
 *   dtx/dz = sigma * kappa * (q/p) * |v| * ( tx*ty*Bx - (1 + tx^2)*By + ty*Bz )
 *   dty/dz = sigma * kappa * (q/p) * |v| * ( (1 + ty^2)*Bx - tx*ty*By - tx*Bz )
 *   dqop/dz = 0                                       (no energy loss in the field: see propagate_to_plane())
 *   dt/dz  = sigma * |v| * sqrt(1 + (m/|q|)^2 (q/p)^2) / c   (time of flight of a particle m, |q|)
 *
 * with q the charge in units of e. The curvature depends on q/p only and is valid for any charge; the charge enters
 * separately only the time of flight, through 1/beta = sqrt(1 + m^2/p^2) with p = |q| / |q/p|.
 *
 * These six derivatives form the right-hand side phi (f in the code) of dx/dz = phi(x, z), with x the state vector.
 * For a straight track (q/p = 0) the time of flight uses beta = 1 and the particle has no effect.
 *
 * The equations are integrated with the classical fourth-order Runge-Kutta scheme; the field is read through a
 * sand::magnetic_field at the position of each of the four stages, so the scheme is a true RK4 in a non-uniform field
 * too. The Jacobian
 * F = d(state at z1)/d(state at z0) is integrated together with the state with the same stages, using dF/dz = A F
 * with A = dphi/dx. The derivatives of the field with respect to the position are neglected in A, which is exact for
 * a uniform field.
 *
 * The derivation of these equations and of the Jacobian is in docs/kalman/propagation.md, sections "Propagator f"
 * and "Propagation matrix F".
 *
 * detail::propagate_to_plane_without_material() solves these equations; propagate_to_plane() also crosses the layers of
 * a sand::material_model: energy loss and multiple scattering are applied at the centre of each layer
 * (material_step.hpp; docs/kalman/propagation.md, section "Material effects").
 */

/**
 * @namespace sand::tracker::kalman
 * @brief Kalman filter library for the SAND tracker: track state, propagation in a magnetic field, wire measurement
 * models, update and smoother. The measurement model applies to drift chambers and straw tubes alike.
 *
 * Two libraries. sand_tracker_tracker_kalman has the formulas as plain functions, one file per concept, which receive
 * the field, the material, the constants of the wire and the step as arguments. sand_tracker_kalman_engine has the
 * annealing filter (kalman/), the conversions to the tracker types (kalman_bridge/) and the global
 * sand::tracker::kalman::engine with the settings of the job.
 */
/**
 * @namespace sand::tracker::kalman::detail
 * @brief Helpers that are not part of the public interface of the library.
 *
 * The functions in this namespace (detail::derivatives(), detail::propagate_to_plane_without_material(),
 * detail::wire_distance(), detail::symmetrize()) are building blocks of the public functions propagate_to_plane(),
 * expected_tdc(), wire_side(), update() and smooth(). Reconstruction modules should not call them. They are
 * declared in the headers, and not hidden in the .cpp files, only because the standalone tests check them directly
 * against analytic results, finite differences and exact expectations.
 * See docs/kalman/usage.md, section "Public interface and namespace detail".
 */

namespace sand::tracker::kalman {

  /// Curvature constant kappa = CLHEP::c_light * CLHEP::tesla [MeV / (mm T)]: p = kappa |q| B R, with the field B a
  /// number in tesla
  inline constexpr double s_kappa = CLHEP::c_light * CLHEP::tesla;

  /// A propagation fails if |tx| or |ty| exceeds this
  inline constexpr double s_max_slope = 1000.;

  /// A propagated state.
  struct propagation {
    sand::tracker::state state;              ///< State on the target plane, with its covariance
    sand::tracker::state::matrix_t jacobian; ///< The 6 x 6 matrix F, d(state)/d(initial state)
  };

  /// What every propagation of a job shares: the arguments of propagate_to_plane() that always go together.
  struct propagation_setup {
    const sand::magnetic_field& field;    ///< Magnetic field, that of sand::geoinfo
    const sand::material_model& material; ///< Material, that of sand::tracker::tracker_material
    double max_step;                      ///< Maximum Runge-Kutta step [mm], finite and positive
  };

  namespace detail {

    /**
     * @brief Right-hand side phi (f in the code) and its Jacobian A = dphi/dx for the equations above.
     *
     * See docs/kalman/propagation.md, sections "Propagator f" and "Propagation matrix F".
     * @param s     State vector
     * @param sigma Sign of p_z
     * @param particle Particle (mass and |q|), used only for the time of flight
     * @param b     Field at the position of s [T]
     * @param f     Output: phi = d(state)/dz
     * @param A     Output: A = dphi/d(state)
     */
    void derivatives(const state::vector_t& s, int sigma, const sand::particle& particle, const sand::dir_3d& b,
                     state::vector_t& f, state::matrix_t& A);

    /**
     * @brief Propagate a state to the plane z through the magnetic field only, without material.
     *
     * The stretches of propagate_to_plane() between two layers.
     *
     * @param in       Initial state (its covariance is transported)
     * @param z        Target plane [mm], upstream or downstream of in.z
     * @param particle Particle (mass and |q|), used only for the time of flight (no effect for q/p = 0, where beta = 1)
     * @param field    Magnetic field, read at each Runge-Kutta stage (field in T at a global position in mm)
     * @param max_step Maximum Runge-Kutta step [mm], finite and positive (not checked)
     * @return The propagated state, or nothing if the track becomes too steep (s_max_slope)
     * @pre particle is charged, not checked
     *
     * The direction of motion is a property of the particle (in.motion) and is not changed by propagating to a
     * plane on the other side: propagating a forward-going track to smaller z simply runs the equations backwards.
     *
     * See docs/kalman/propagation.md, section "Propagator f".
     */
    std::optional<propagation> propagate_to_plane_without_material(const state& in, double z,
                                                                   const sand::particle& particle,
                                                                   const sand::magnetic_field& field, double max_step);

  } // namespace detail

  /**
   * @brief Propagate a state to the plane z through the magnetic field and the material.
   * @param in       Initial state (its covariance is transported)
   * @param z        Target plane [mm], upstream or downstream of in.z
   * @param particle Particle (mass and |q|): time of flight, momentum p = |q| / |q/p|, energy loss and scattering
   *                 angle
   * @param radiation_lengths Radiation lengths traversed by the whole track, for the logarithm of the Highland
   *                 formula [X0], the same for every layer (highland_theta0()): in a fit, the material along the seed
   *                 line from the first to the last site; in the track finder, the material of the stretch
   * @param setup    Field, material and step
   * @return The propagated state, or nothing if the track becomes too steep or stops in the material
   * @throws std::invalid_argument, before any computation and whether layers are crossed or not, for an electron or a
   *         positron (reject_electron(), until issue 174) or if radiation_lengths is negative or not finite
   *         (check_traversed_radiation_lengths())
   *
   * For each crossed layer, in order: propagate in the field to the layer centre, apply the energy loss to q/p and add
   * the scattering noise (material_step()); then propagate to z. The energy is lost when the propagation goes along the
   * motion and gained when it goes against it (energy_loss_sign()).
   *
   * The covariance is accumulated step by step as C <- F_k C F_k^T + Q_k, so the returned covariance includes the
   * noise. The jacobian is the product of all the Jacobians, field and material steps, without noise, as the smoother
   * expects. With no layers crossed the result is the one of detail::propagate_to_plane_without_material(),
   * bit for bit.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<propagation> propagate_to_plane(const state& in, double z, const sand::particle& particle,
                                                double radiation_lengths, const propagation_setup& setup);

} // namespace sand::tracker::kalman
