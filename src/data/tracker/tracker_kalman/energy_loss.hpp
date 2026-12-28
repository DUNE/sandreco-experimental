#pragma once

#include <tracker/z_direction.h>

#include <material/material_properties.hpp>
#include <particle_table/particle.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <boost/container/static_vector.hpp>

#include <cstddef>

/**
 * @file energy_loss.hpp
 * @brief Energy loss in a thin layer: mean loss (Bethe-Bloch with the Sternheimer density effect), its fluctuations
 * (Bohr variance), and the model of a layer as a mixture of components.
 *
 * Units are those of the library (propagation.hpp), with two exceptions in sand::material_properties: the density in
 * g/cm3 and <Z/A> in mol/g, the units of the PDG tables of atomic and nuclear properties.
 *
 * See docs/kalman/propagation.md, section "Material effects".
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
   * @param particle Particle: the mass M gives beta, gamma and Tmax, the charge the factor q^2
   * @param l   Layer (density, Z/A, I and the Sternheimer parameters of its material are used)
   * @return dE/dx = K q^2 (Z/A) rho / beta^2 * [ 0.5 ln(2 me beta^2 gamma^2 Tmax / I^2) - beta^2 - delta/2 ] [MeV/mm],
   *         with K = s_bethe_k, me = CLHEP::electron_mass_c2, Tmax = 2 me beta^2 gamma^2 / (1 + 2 gamma me/M +
   *         (me/M)^2) and delta from density_effect_delta().
   *
   * With sand::density_effect{} (no Sternheimer parameters) delta is zero: in graphite this overestimates dE/dx by about
   * 4% at 300 MeV/c, 10% at 1 GeV/c and 15% at 3 GeV/c for a muon. Shell corrections and higher-order terms are
   * neglected. Below the validity range of the formula the bracket can become negative; the value is returned as is
   * and the caller treats a non-positive result as a stopped particle.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  double bethe_bloch(double p, const sand::particle& particle, const sand::material_layer& l);

  /**
   * @brief Maximum energy transfer to a free electron in a single collision.
   * @param p   Momentum [MeV]
   * @param particle Particle: the mass M
   * @return Tmax = 2 me beta^2 gamma^2 / (1 + 2 gamma me/M + (me/M)^2) [MeV], me = CLHEP::electron_mass_c2. The value
   *         used by bethe_bloch() and bohr_energy_variance().
   */
  double max_energy_transfer(double p, const sand::particle& particle);

  /**
   * @brief Scale xi of the energy-loss fluctuations in a path through a layer.
   * @param p      Momentum [MeV]
   * @param particle Particle: the mass gives beta, the charge the factor q^2
   * @param l      Layer (density and Z/A of its material are used)
   * @param length Path length in the material [mm]
   * @return xi = (K/2) q^2 <Z/A> rho length / beta^2 [MeV], with K = s_bethe_k (Particle Data Group, Review of Particle
   *         Physics, "Passage of particles through matter", most probable energy loss); zero for length <= 0.
   */
  double landau_xi(double p, const sand::particle& particle, const sand::material_layer& l, double length);

  /**
   * @brief Variance of the energy loss in a layer, Gaussian (Bohr) limit.
   * @param p      Momentum [MeV]
   * @param particle Particle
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
   *
   * The material step adds it as the noise of the energy loss, at the midpoint energy: the variance over the whole
   * range of energy transfers is the noise a Kalman filter needs (a Gaussian with the width of the Landau core was
   * compared and rejected, see docs/kalman/propagation.md, section "Energy-loss fluctuations").
   */
  double bohr_energy_variance(double p, const sand::particle& particle, const sand::material_layer& l, double length);

  /**
   * @brief Largest number of components of an energy-loss model, and so of the mixture of material effects of a layer.
   *
   * Every particle supported today has one component. The bremsstrahlung of e+- (issue 174) replaces it with a
   * Bethe-Heitler mixture of at most 6 components (the Gaussian-mixture approximations of the Bethe-Heitler
   * distribution used by Gaussian-sum filters have up to 6 components), each with the ionisation: 6 is enough. The
   * mixtures are boost::container::static_vector of this capacity, so that a layer crossed needs no heap allocation.
   * Add a component with add_component(), which checks the capacity; past it, push_back() and the construction from a
   * list throw the std::bad_alloc of Boost.
   */
  inline constexpr std::size_t max_energy_loss_components = 6;

  /**
   * @brief One component of the energy-loss model of a layer: the ionisation and a discrete fraction of the energy.
   *
   * Along the motion the component first loses energy by ionisation, bethe_bloch() integrated through the layer (with
   * the variance bohr_energy_variance()), then keeps the fraction z of the energy left, E_out = z E_in, with mean
   * `kept_fraction` and variance `kept_fraction_variance` (the form of a Bethe-Heitler component of the bremsstrahlung,
   * issue 174). Against the motion the step is inverted: the energy is divided by the mean of z, then the ionisation
   * loss is given back. With kept_fraction = 1 and kept_fraction_variance = 0 (the default) the component is the
   * ionisation only, as for every particle today. The ionisation is the same for all components: they differ only in
   * the weight and in z.
   *
   * See docs/kalman/propagation.md, section "Mixture of energy-loss components".
   */
  struct energy_loss_component {
    double weight;                     ///< Weight in the mixture: positive and finite; the weights of a model sum to 1
    double kept_fraction{1.};          ///< Mean of z = E_out / E_in of the discrete loss along the motion; positive
    double kept_fraction_variance{0.}; ///< Variance of z; zero or positive
  };

  /// Energy-loss model of a layer: a mixture of at most max_energy_loss_components components.
  using energy_loss_mixture = boost::container::static_vector<energy_loss_component, max_energy_loss_components>;

  /**
   * @brief Reject electrons and positrons, for which the energy loss of the library does not hold.
   *
   * The model is that of heavy charged particles: Bethe-Bloch with the maximum energy transfer to a free electron of a
   * distinguishable particle, the Bohr variance, and no bremsstrahlung. Called where the model is chosen
   * (energy_loss_model(), the material steps) and, so that the error comes before any computation, at the entry of
   * propagate() with material and of daf_fit(), hence of every fit of a session.
   *
   * @param particle The particle
   * @param caller   Name of the calling function, for the message
   * @throws std::invalid_argument if is_electron(particle.pdg), until their energy-loss model exists (issue 174)
   */
  void reject_electron(const sand::particle& particle, const char* caller);

  /**
   * @brief Energy-loss model of a path through a layer, as a mixture of components.
   * @param particle Particle
   * @param l      Layer
   * @param length Path length in the material [mm]
   * @return Today one component of weight 1, the ionisation with no discrete fraction, whatever the arguments: every
   *         particle supported today has one component.
   * @throws std::invalid_argument for an electron or a positron (reject_electron()), until issue 174.
   *
   * The bremsstrahlung of e+- (issue 174) is the next process: its Bethe-Heitler mixture, a function of length / X0,
   * will be returned here for electrons and positrons, each component with the ionisation, and the rejection of light
   * hypotheses will be lifted for them. The arguments are those that such a process needs.
   *
   * See docs/kalman/propagation.md, section "Mixture of energy-loss components".
   */
  energy_loss_mixture energy_loss_model(const sand::particle& particle, const sand::material_layer& l, double length);

  /**
   * @brief Whether a propagation from z_from to z_to goes along the motion of the particle.
   * @param motion    Direction of motion of the particle
   * @param z_from    Starting plane [mm]
   * @param z_to      Target plane [mm]
   * @return +1 if sign(z_to - z_from) == sign(motion) (the particle loses energy), -1 otherwise (backward fit or
   *         smoother: the particle gains the energy it lost).
   */
  int energy_loss_sign(z_direction motion, double z_from, double z_to);

} // namespace sand::tracker::kalman
