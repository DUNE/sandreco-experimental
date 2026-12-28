#pragma once

#include <tracker/state.h>

#include <particle_table/particle.hpp>

#include <Geant4/CLHEP/Units/SystemOfUnits.h>

/**
 * @file multiple_scattering.hpp
 * @brief Multiple scattering in a thin layer: the Highland angle and its noise on the slopes.
 *
 * The momentum is p = |q| / |q/p|, and |q| in the formula is the absolute value of the charge of the particle. Units
 * are those of the library (propagation.hpp). See docs/kalman/propagation.md, section "Process noise matrix Q".
 */

namespace sand::tracker::kalman {

  /// Empirical constant of the Highland formula, 13.6 MeV (Particle Data Group, Review of Particle Physics, "Passage
  /// of particles through matter", multiple scattering through small angles).
  inline constexpr double s_highland_e0 = 13.6 * CLHEP::MeV;

  /// Coefficient of the logarithmic term of the Highland formula, 0.038 (same source as s_highland_e0).
  inline constexpr double s_highland_log_coefficient = 0.038;

  /**
   * @brief RMS of the projected multiple scattering angle of one layer of a track, Highland formula with the
   * logarithm on the radiation lengths traversed by the track.
   * @param p      Momentum [MeV]
   * @param particle Particle: the mass gives beta, the charge the factor |q|
   * @param length Path length L in the layer [mm]
   * @param x0     Radiation length X0 of the layer [mm]
   * @param traversed_radiation_lengths Radiation lengths T traversed by the track: in a fit, approximated by the
   *               material along the seed line from the first to the last site; in a propagation outside a fit, the
   *               material of that propagation (sand::material_model::radiation_lengths()). For a single slab crossed
   *               alone, its own L/X0.
   * @return theta0 = 13.6 MeV / (beta p) * |q| * sqrt(L/X0) * (1 + 0.038 ln(T' q^2 / beta^2)) [rad], with
   *         T' = max(T, L/X0), clamped at zero for the (unphysically) thin tracks where the bracket becomes negative;
   *         zero for L <= 0 or for a momentum that is not positive and finite. The form of the Particle Data Group
   *         (Review of Particle Physics, "Passage of particles through matter", multiple scattering through small
   *         angles), with the path length and the logarithm on the total thickness crossed.
   *
   * For constant momentum, the squares of the angles of layers whose L/X0 sum to T add up to the square of the angle
   * of the whole material T: the variance of each layer is proportional to its own L/X0, and the logarithm, fitted
   * by Highland on the total material crossed, is that of the track. T' is at least L/X0 because the track crosses at
   * least this layer.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  double highland_theta0(double p, const sand::particle& particle, double length, double x0,
                         double traversed_radiation_lengths);

  /**
   * @brief Check the traversed radiation lengths given to a material step.
   * @param traversed_radiation_lengths T [X0]
   * @param caller Name of the calling function, for the message
   * @throws std::invalid_argument if traversed_radiation_lengths is negative, NaN or infinite
   */
  void check_traversed_radiation_lengths(double traversed_radiation_lengths, const char* caller);

  /**
   * @brief Process noise of a thin scatterer on the slopes.
   * @param theta0 RMS projected scattering angle [rad]
   * @param tx, ty Slopes at the scatterer
   * @return Q with, for N^2 = 1 + tx^2 + ty^2, Q(tx,tx) = theta0^2 (1 + tx^2) N^2, Q(ty,ty) = theta0^2 (1 + ty^2) N^2,
   *         Q(tx,ty) = theta0^2 tx ty N^2 and all other elements zero.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  state::sym_matrix_t scattering_noise(double theta0, double tx, double ty);

} // namespace sand::tracker::kalman
