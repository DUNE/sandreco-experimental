#pragma once

#include <kalman/particle.hpp>

#include <common/sand.h>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>
#include <Math/SMatrix.h>
#include <Math/SVector.h>

#include <cmath>

/**
 * @file state.hpp
 * @brief Track state on a plane at fixed z, used by the tracker Kalman filter.
 *
 * Units used throughout sand::tracker::kalman:
 *  - lengths in mm, times in ns, momenta and masses in MeV: the CLHEP internal units, so values from CLHEP (for
 *    example CLHEP::c_light in mm/ns) can be used directly;
 *  - magnetic field in T, as a plain number: as given by sand::field_probe, in the "field_model" key of sand::geoinfo
 *    and in the values of the GDML. It is not converted to CLHEP internal units (where 1 T = CLHEP::tesla = 0.001).
 *
 * Physical constants come from CLHEP (Geant4/CLHEP/Units/PhysicalConstants.h and SystemOfUnits.h), with qualified
 * names; masses and charges come from the particle hypothesis (particle.hpp), which the bridge gets from
 * sand::particle_table. The curvature constant is not written as a number: it is derived as
 *
 *   kappa = CLHEP::c_light * CLHEP::tesla = 0.299792458 MeV / (mm T)
 *
 * so that p [MeV] = kappa * |q| * B [T] * R [mm], q in units of e. See docs/kalman/conventions.md,
 * section "Units, frame and field".
 *
 * The state vector is (x, y, tx, ty, q/p, t) at the reference plane z:
 *  - x, y   : position on the plane [mm]
 *  - tx, ty : slopes dx/dz, dy/dz
 *  - q/p    : charge over momentum [1/MeV], charge in units of e. The curvature depends on q/p only; the momentum
 *             p = |q| / |q/p| needs the absolute charge of the particle hypothesis (particle.hpp)
 *  - t      : time at which the particle crosses the plane [ns]
 *
 * The time parameter is the track time on the reference plane: the track t0, in the sense used by the
 * reconstruction, is the value of t on the first (or vertex) plane.
 *
 * Since z is the independent variable, the state also carries the sign of p_z (direction, sigma in the formulas): +1
 * for a particle moving towards larger z, -1 for one moving towards smaller z.
 *
 * Since z is the independent variable, a track is described on planes of fixed z only: a track parallel to the planes
 * (p_z = 0) cannot be represented, and the propagation stops when |tx| or |ty| exceed propagator_config::max_slope.
 *
 * See docs/kalman/conventions.md, section "State x and covariance C".
 */

/**
 * @namespace sand::tracker::kalman
 * @brief Kalman filter library for the SAND tracker: track state, propagation in a magnetic field, wire measurement
 * models, update and smoother. The measurement model applies to drift chambers and straw tubes alike.
 *
 * Two libraries. The core, sand_tracker_kalman, is independent of the digit format and of the geometry service: it
 * takes the field as a sand::field_probe, the particle as a particle_hypothesis, and the calibration and settings as
 * values; sand::tracker::kalman::session holds them for one caller. The engine layer, sand_tracker_kalman_engine,
 * holds the configuration of the job in the complex data object sand::tracker::kalman::engine, which makes the
 * sessions with the field of sand::geoinfo. The bridge, sand_tracker_kalman_bridge, converts PDG codes to hypotheses
 * with sand::particle_table and the Kalman tracks to the tracker types.
 */
/**
 * @namespace sand::tracker::kalman::detail
 * @brief Helpers that are not part of the public interface of the library.
 *
 * The functions in this namespace (detail::derivatives(), detail::wire_distance(), detail::symmetrize()) are building
 * blocks of the public functions propagate(), wire_time(), wire_side(), drift_radius(), update() and smooth().
 * Reconstruction modules should not call them. They are declared in the headers, and not hidden in the .cpp files, only
 * because the standalone tests check them directly against analytic results, finite differences and exact expectations.
 * See docs/kalman/usage.md, section "Public interface and namespace detail".
 */

namespace sand::tracker::kalman {

  inline constexpr unsigned int s_dim = 6; ///< Dimension of the state vector

  /// Indices of the state vector components.
  enum par : unsigned int { X = 0, Y = 1, TX = 2, TY = 3, QOP = 4, T = 5 };

  using vector_t     = ROOT::Math::SVector<double, s_dim>;        ///< State vector
  using matrix_t     = ROOT::Math::SMatrix<double, s_dim, s_dim>; ///< General 6 x 6 matrix (Jacobians)
  using sym_matrix_t = ROOT::Math::SMatrix<double, s_dim, s_dim, ROOT::Math::MatRepSym<double, s_dim>>; ///< Covariance
  using row_t        = ROOT::Math::SVector<double, s_dim>; ///< A 1 x s_dim measurement matrix, stored as a vector

  /**
   * @brief Track state on the plane z: parameters, covariance and direction of motion.
   *
   * par is the storage of the parameters and the only way to write them; the named accessors read them, for formulas
   * written with the names of the parameters. The matrix algebra uses par and the indices of the enum par.
   *
   * See docs/kalman/conventions.md, section "State x and covariance C", for the parameters, their units and the
   * covariance.
   */
  struct state {
    double z{0};        ///< Reference plane [mm]
    vector_t par{};     ///< (x, y, tx, ty, q/p, t)
    sym_matrix_t cov{}; ///< Covariance of par
    int direction{+1};  ///< Sign of p_z

    double x() const { return par[X]; }     ///< Position x on the plane [mm]
    double y() const { return par[Y]; }     ///< Position y on the plane [mm]
    double tx() const { return par[TX]; }   ///< Slope dx/dz
    double ty() const { return par[TY]; }   ///< Slope dy/dz
    double qop() const { return par[QOP]; } ///< Charge over momentum [1/MeV], charge in units of e
    double t() const { return par[T]; }     ///< Time at which the particle crosses the plane [ns]
    /// Position (x, y, z) on the plane [mm]
    sand::pos_3d position() const { return sand::pos_3d(par[X], par[Y], z); }
  };

} // namespace sand::tracker::kalman
