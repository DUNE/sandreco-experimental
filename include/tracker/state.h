#pragma once

#include <common/data.h>
#include <common/sand.h>

#include <Math/SMatrix.h>
#include <Math/SVector.h>

namespace sand::tracker {

  /**
   * @brief State of a track on a plane of fixed z: parameters, covariance and direction of motion.
   *
   * Lengths in mm, times in ns, momenta in MeV. Since z is the independent variable, a track parallel to the planes
   * (p_z = 0) has no state, and the state carries the sign of p_z apart.
   *
   * The named accessors read the parameters; the matrix algebra uses par and cov with the indices of component.
   * See docs/kalman/conventions.md, section "State x and covariance C".
   */
  struct state {
    static constexpr unsigned int s_dim = 6; ///< Number of parameters

    /// Position of each parameter in par and in cov.
    enum component : unsigned int {
      X   = 0, ///< Position x on the plane [mm]
      Y   = 1, ///< Position y on the plane [mm]
      TX  = 2, ///< Slope dx/dz
      TY  = 3, ///< Slope dy/dz
      QOP = 4, ///< Charge over momentum [1/MeV], charge in units of e
      T   = 5  ///< Time at which the particle crosses the plane [ns]
    };

    using vector_t = ROOT::Math::SVector<double, s_dim>;        ///< Parameters
    using matrix_t = ROOT::Math::SMatrix<double, s_dim, s_dim>; ///< General 6 x 6 matrix (Jacobians)
    using sym_matrix_t =
        ROOT::Math::SMatrix<double, s_dim, s_dim, ROOT::Math::MatRepSym<double, s_dim>>; ///< Covariance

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

} // namespace sand::tracker

UFW_DECLARE_UNMANAGED_DATA(sand::tracker::state)
