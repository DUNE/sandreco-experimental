#pragma once

#include <kalman/particle.hpp>
#include <kalman/state.hpp>

#include <material/material_budget.hpp>
#include <material/material_properties.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <optional>
#include <vector>

/**
 * @file material.hpp
 * @brief Material effects for the tracker Kalman filter: multiple scattering (Highland), mean energy loss (Bethe-Bloch
 * with the Sternheimer density effect) and its fluctuations (Bohr variance) in a thin layer.
 *
 * Material is described as a sequence of thin slabs perpendicular to z, sand::material_layer, with the properties of
 * their material, sand::material_properties (src/data/common/material). The core does not know where the material
 * comes from: the caller provides a sand::material_probe bound to an implementation of sand::material_budget, as it
 * provides the field through a sand::field_probe. The particle enters through its particle_hypothesis: the momentum is
 * p = |q| / |q/p|, and the charge factors of the formulas (|q| in Highland, q^2 in Bethe-Bloch) use its abs_charge.
 *
 * Units are those of the library (state.hpp), with two exceptions in sand::material_properties: the density in g/cm3
 * and <Z/A> in mol/g, the units of the PDG tables of atomic and nuclear properties.
 *
 * See docs/kalman/propagation.md, sections "Process noise matrix Q" and "Material effects".
 */

namespace sand::tracker::kalman {

  /**
   * @brief Bethe-Bloch constant K = 4 pi N_A r_e^2 m_e c^2, derived from the CLHEP constants.
   *
   * In library units, MeV mm2/mol (CLHEP::mole = 1). The standalone test bethe_constant_vs_pdg compares it with the
   * value of the Particle Data Group (Review of Particle Physics, "Passage of particles through matter").
   */
  inline constexpr double s_bethe_k = 4. * CLHEP::pi * CLHEP::Avogadro * CLHEP::classic_electr_radius
                                    * CLHEP::classic_electr_radius * CLHEP::electron_mass_c2;

  /// Empirical constant of the Highland formula, 13.6 MeV (Particle Data Group, Review of Particle Physics, "Passage
  /// of particles through matter", multiple scattering through small angles).
  inline constexpr double s_highland_e0 = 13.6 * CLHEP::MeV;

  /// Coefficient of the logarithmic term of the Highland formula, 0.038 (same source as s_highland_e0).
  inline constexpr double s_highland_log_coefficient = 0.038;

  /**
   * @brief Path length of a straight track through a layer.
   * @param l      The layer
   * @param tx, ty Slopes of the track
   * @return L = thickness * sqrt(1 + tx^2 + ty^2) [mm]
   */
  double layer_path_length(const sand::material_layer& l, double tx, double ty);

  /**
   * @brief RMS of the projected multiple scattering angle, Highland formula.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis: the mass gives beta, abs_charge the factor |q|
   * @param length Path length in the material [mm]
   * @param x0     Radiation length [mm]
   * @return theta0 = 13.6 MeV / (beta p) * |q| * sqrt(L/X0) * (1 + 0.038 ln(L q^2 / (X0 beta^2))) [rad], clamped at
   *         zero for the (unphysically) thin layers where the bracket becomes negative; zero for L <= 0 or for a
   *         momentum that is not positive and finite.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  double highland_theta0(double p, const particle_hypothesis& hyp, double length, double x0);

  /**
   * @brief Process noise of a thin scatterer on the slopes.
   * @param theta0 RMS projected scattering angle [rad]
   * @param tx, ty Slopes at the scatterer
   * @return Q with, for N^2 = 1 + tx^2 + ty^2, Q(tx,tx) = theta0^2 (1 + tx^2) N^2, Q(ty,ty) = theta0^2 (1 + ty^2) N^2,
   *         Q(tx,ty) = theta0^2 tx ty N^2 and all other elements zero.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  sym_matrix_t scattering_noise(double theta0, double tx, double ty);

  /**
   * @brief Density effect correction delta of the Bethe-Bloch formula, Sternheimer parametrisation.
   * @param beta_gamma p / M of the particle
   * @param d          Sternheimer parameters of the material
   * @return delta (dimensionless); zero if the parameters are not set.
   *
   * The PDG parameters are fitted separately in each range of X, so delta can have a small step at X = x0 for
   * conductors (about 0.01 in graphite, i.e. 0.1% of dE/dx at beta gamma close to 1).
   */
  double density_effect_delta(double beta_gamma, const sand::density_effect& d);

  /**
   * @brief Mean energy loss per unit length, Bethe-Bloch formula with the density effect correction.
   * @param p   Momentum [MeV]
   * @param hyp Particle hypothesis: the mass M gives beta, gamma and Tmax, abs_charge the factor q^2
   * @param l   Layer (density, Z/A, I and the Sternheimer parameters of its material are used)
   * @return dE/dx = K q^2 (Z/A) rho / beta^2 * [ 0.5 ln(2 me beta^2 gamma^2 Tmax / I^2) - beta^2 - delta/2 ] [MeV/mm],
   *         with K = s_bethe_k, me = CLHEP::electron_mass_c2, Tmax = 2 me beta^2 gamma^2 / (1 + 2 gamma me/M +
   *         (me/M)^2) and delta from density_effect_delta().
   *
   * With sand::density_effect{} (no Sternheimer parameters) delta is zero: in graphite this overestimates dE/dx by about 4%
   * at 300 MeV/c, 10% at 1 GeV/c and 15% at 3 GeV/c for a muon. Shell corrections and higher-order terms are
   * neglected. Below the validity range of the formula the bracket can become negative; the value is returned as is
   * and the caller treats a non-positive result as a stopped particle.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  double bethe_bloch(double p, const particle_hypothesis& hyp, const sand::material_layer& l);

  /**
   * @brief Maximum energy transfer to a free electron in a single collision.
   * @param p   Momentum [MeV]
   * @param hyp Particle hypothesis: the mass M
   * @return Tmax = 2 me beta^2 gamma^2 / (1 + 2 gamma me/M + (me/M)^2) [MeV], me = CLHEP::electron_mass_c2. The value
   *         used by bethe_bloch() and bohr_energy_variance().
   */
  double max_energy_transfer(double p, const particle_hypothesis& hyp);

  /**
   * @brief Scale xi of the energy-loss fluctuations in a path through a layer.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis: the mass gives beta, abs_charge the factor q^2
   * @param l      Layer (density and Z/A of its material are used)
   * @param length Path length in the material [mm]
   * @return xi = (K/2) q^2 <Z/A> rho length / beta^2 [MeV], with K = s_bethe_k (Particle Data Group, Review of Particle
   *         Physics, "Passage of particles through matter", most probable energy loss); zero for length <= 0.
   */
  double landau_xi(double p, const particle_hypothesis& hyp, const sand::material_layer& l, double length);

  /**
   * @brief Variance of the energy loss in a layer, Gaussian (Bohr) limit.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis
   * @param l      Layer
   * @param length Path length in the material [mm]
   * @return var(E) = xi Tmax (1 - beta^2/2) [MeV^2], with xi from landau_xi() and Tmax from max_energy_transfer().
   *
   * It is the variance of the loss to free electrons with the Rutherford cross section up to Tmax (Particle Data
   * Group, Review of Particle Physics, "Passage of particles through matter", section "Fluctuations in energy loss";
   * the Gaussian width of Geant4, G4UniversalFluctuation::Dispersion(), with the cut at Tmax). When kappa = xi / Tmax
   * is large (slow particles) it is the width of a Gaussian distribution; when kappa is small (fast muons and pions in
   * thin layers) the distribution is a Landau and the variance is dominated by rare collisions near Tmax, which still
   * change the momentum of the track.
   */
  double bohr_energy_variance(double p, const particle_hypothesis& hyp, const sand::material_layer& l, double length);

  /// Mean energy loss and its variance, output of energy_loss_in_layer().
  struct energy_loss {
    double rate;     ///< Mean energy loss per unit length dE/dx [MeV/mm]
    double variance; ///< Variance of the energy loss over the path [MeV^2]
  };

  /**
   * @brief Energy-loss model of the material step: mean loss per unit length and variance of the loss in a layer.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis
   * @param l      Layer
   * @param length Path length in the material [mm]
   * @return rate = bethe_bloch(), variance = bohr_energy_variance(): the variance of the ionisation loss over the
   *         whole range of energy transfers, which is the noise a Kalman filter needs (a Gaussian with the width of
   *         the Landau core was compared and rejected, see the documentation).
   *
   * Every contribution to the energy loss of the particle is added here: material_step() integrates the rate and puts
   * the variance in the process noise of q/p, so that another process (bremsstrahlung of e+-, issue 174) is one more
   * term in both members. A non-positive rate is a stopped particle, as for bethe_bloch().
   *
   * See docs/kalman/propagation.md, section "Energy-loss fluctuations".
   */
  energy_loss energy_loss_in_layer(double p, const particle_hypothesis& hyp, const sand::material_layer& l,
                                   double length);

  /**
   * @brief Whether a propagation from z_from to z_to goes along the motion of the particle.
   * @param direction Sign of p_z of the particle
   * @param z_from    Starting plane [mm]
   * @param z_to      Target plane [mm]
   * @return +1 if sign(z_to - z_from) == direction (the particle loses energy), -1 otherwise (backward fit or
   *         smoother: the particle gains the energy it lost).
   */
  int energy_loss_sign(int direction, double z_from, double z_to);

  /// Output of material_step().
  struct material_effects {
    vector_t par;              ///< State parameters after the layer (only q/p changes)
    matrix_t F;                ///< Jacobian d(par out)/d(par in): identity except the q/p row
    sym_matrix_t noise;        ///< Process noise Q: multiple scattering on the slopes, energy-loss fluctuations on q/p
    double energy_change{0};   ///< E_out - E_in [MeV], negative for a loss
    double energy_variance{0}; ///< Variance of the energy loss in the layer [MeV^2], energy_loss::variance at Em
  };

  /**
   * @brief Effect of one thin layer on the state: energy loss on q/p, its fluctuations as noise on q/p and multiple
   * scattering noise on the slopes.
   * @param par       State parameters at the layer
   * @param l         The layer
   * @param hyp       Particle hypothesis: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @return The new parameters, Jacobian and noise, or nothing if the particle stops in the layer.
   * @throws std::invalid_argument if hyp.abs_charge is not positive or hyp.mass is negative or NaN, as propagate().
   *
   * The energy after the layer solves E1 = E0 - loss_sign * L * dE/dx(Em) with Em = (E0 + E1) / 2 (implicit midpoint),
   * dE/dx being energy_loss_in_layer()::rate. The scheme is symmetric: losing and then gaining the energy in the same
   * layer returns the initial energy to the precision of the iteration, so a forward and a backward propagation are
   * exact inverses. The scattering angle is also evaluated at the midpoint momentum. The new q/p is sign(q) |q| / p1.
   * A track with q/p = 0 (infinite momentum) is left unchanged and gets no noise.
   *
   * The energy-loss fluctuations add to the noise Q(q/p, q/p) = (d(q/p)/dE)^2 var(E), with var(E) =
   * energy_loss_in_layer()::variance and d(q/p)/dE = -q E / p^3, both at the midpoint Em. Since Em is the same for
   * the two directions, a forward and a backward step through the layer add the same noise, whatever loss_sign.
   *
   * The q/p row of the Jacobian is analytic given dE/dx and its derivative with respect to the energy, which is
   * taken by central differences:
   *   dE1/dE0 = (1 - s L f'/2) / (1 + s L f'/2),  dE1/dL = -s f / (1 + s L f'/2),  f = dE/dx(Em), f' = df/dE,
   * then d(q/p)/dE = -q E / p^3 (q signed, so |q| cancels in d(q/p)_1/d(q/p)_0) and dL/dtx = thickness * tx / N.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<material_effects> material_step(const vector_t& par, const sand::material_layer& l,
                                                const particle_hypothesis& hyp, int loss_sign);

} // namespace sand::tracker::kalman
