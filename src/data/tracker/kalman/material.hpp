#pragma once

#include <kalman/particle.hpp>
#include <kalman/state.hpp>

#include <material/material_budget.hpp>
#include <material/material_properties.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <array>
#include <cstddef>
#include <initializer_list>
#include <new>
#include <optional>
#include <type_traits>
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
   * @brief RMS of the projected multiple scattering angle, Highland formula, for a thickness crossed alone.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis: the mass gives beta, abs_charge the factor |q|
   * @param length Path length in the material [mm]
   * @param x0     Radiation length [mm]
   * @return theta0 = 13.6 MeV / (beta p) * |q| * sqrt(L/X0) * (1 + 0.038 ln(L q^2 / (X0 beta^2))) [rad], clamped at
   *         zero for the (unphysically) thin layers where the bracket becomes negative; zero for L <= 0 or for a
   *         momentum that is not positive and finite. The form of the Particle Data Group (Review of Particle Physics,
   *         "Passage of particles through matter", multiple scattering through small angles), with the path length.
   *
   * It is the angle of the whole thickness L: the material step uses the overload with the thickness of the track.
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  double highland_theta0(double p, const particle_hypothesis& hyp, double length, double x0);

  /**
   * @brief RMS of the projected multiple scattering angle of one layer of a track, Highland formula with the
   * logarithm on the thickness of the track.
   * @param p               Momentum [MeV]
   * @param hyp             Particle hypothesis: the mass gives beta, abs_charge the factor |q|
   * @param length          Path length in the layer [mm]
   * @param x0              Radiation length of the layer [mm]
   * @param track_thickness Thickness T of the track in radiation lengths (scattering_context::track_thickness)
   * @return theta0 = 13.6 MeV / (beta p) * |q| * sqrt(L/X0) * (1 + 0.038 ln(T' q^2 / beta^2)) [rad], with
   *         T' = max(T, L/X0); clamped and zero as the overload without T. With T = 0 (or T <= L/X0) it is that
   *         overload.
   *
   * For constant momentum, the squares of the angles of layers whose L/X0 sum to T add up to the square of the angle
   * of the whole thickness T: the variance of each layer is proportional to its own L/X0, and the logarithm, fitted
   * by Highland on the total thickness crossed, is that of the track. T' is at least L/X0 because the track crosses at
   * least this layer.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  double highland_theta0(double p, const particle_hypothesis& hyp, double length, double x0, double track_thickness);

  /**
   * @brief What the multiple scattering of a material step needs besides the layer and the particle: the thickness of
   * the track, on which the logarithm of the Highland formula is evaluated.
   *
   * It is passed explicitly to every material step (material_step(), material_step_mixture(), propagate() with
   * material). Its value depends on who propagates:
   *  - a fit (daf_fit(), session::fit()) computes it once per fit with track_thickness(), from the material crossed by
   *    the seed from its plane to the last site, and uses it in every pass and in both directions; the caller gives
   *    none;
   *  - a propagation outside a fit (session::propagate()) uses the configured value, the key
   *    `material_model.propagation_track_thickness` of the engine;
   *  - the overloads that take a material probe from the caller take the context from the caller too.
   *
   * See docs/kalman/propagation.md, section "Process noise matrix Q".
   */
  struct scattering_context {
    /// T: thickness of the track in radiation lengths, the sum of L / X0 of its layers with the path length L at the
    /// slopes of the track. Zero or positive, and finite; zero gives the formula per layer (see highland_theta0()).
    double track_thickness;
  };

  /**
   * @brief Check a scattering context.
   * @param ms     The context
   * @param caller Name of the calling function, for the message
   * @throws std::invalid_argument if ms.track_thickness is negative, NaN or infinite
   */
  void check_scattering_context(const scattering_context& ms, const char* caller);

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

  /// Mean energy loss per unit length and variance of the loss over a path: a continuous energy-loss term.
  struct energy_loss {
    double rate;     ///< Mean energy loss per unit length dE/dx [MeV/mm]
    double variance; ///< Variance of the energy loss over the path [MeV^2]
  };

  /**
   * @brief Ionisation term of the energy-loss model: mean loss per unit length and variance of the loss in a layer.
   * @param p      Momentum [MeV]
   * @param hyp    Particle hypothesis
   * @param l      Layer
   * @param length Path length in the material [mm]
   * @return rate = bethe_bloch(), variance = bohr_energy_variance(): the variance of the ionisation loss over the
   *         whole range of energy transfers, which is the noise a Kalman filter needs (a Gaussian with the width of
   *         the Landau core was compared and rejected, see the documentation). A non-positive rate is a stopped
   *         particle, as for bethe_bloch().
   *
   * It is the continuous loss of every component of energy_loss_model(), applied by material_step_mixture().
   *
   * See docs/kalman/propagation.md, section "Energy-loss fluctuations".
   */
  energy_loss ionisation_energy_loss(double p, const particle_hypothesis& hyp, const sand::material_layer& l,
                                     double length);

  /**
   * @brief Largest number of components of an energy-loss model, and so of the mixture of material effects of a layer.
   *
   * Every particle supported today has one component. The bremsstrahlung of e+- (issue 174) replaces it with a
   * Bethe-Heitler mixture of at most 6 components (the Gaussian-mixture approximations of the Bethe-Heitler
   * distribution used by Gaussian-sum filters have up to 6 components), each with the ionisation: 6 is enough. The
   * mixtures are fixed_capacity_vector of this capacity, so that a layer crossed needs no heap allocation.
   */
  inline constexpr std::size_t max_energy_loss_components = 6;

  /**
   * @brief Throws std::length_error, through UFW_EXCEPT: a fixed_capacity_vector of capacity `capacity` is full.
   * @param capacity Capacity of the vector
   * @throws std::length_error always
   */
  [[noreturn]] void fixed_capacity_exceeded(std::size_t capacity);

  /**
   * @brief Vector with the storage of N elements inside the object: no heap allocation.
   * @tparam T Element type, trivially destructible and copy constructible
   * @tparam N Capacity
   *
   * The storage is not initialised: an element is constructed only when it is added. Adding an element to a full
   * vector throws std::length_error.
   */
  template <class T, std::size_t N>
  class fixed_capacity_vector {
    static_assert(std::is_trivially_destructible_v<T>, "fixed_capacity_vector never destroys its elements");

   public:
    /// Empty vector
    fixed_capacity_vector() {}

    /// @brief Vector of the given elements
    /// @param init Elements
    /// @throws std::length_error if there are more than N
    fixed_capacity_vector(std::initializer_list<T> init) {
      for (auto const& x : init) {
        push_back(x);
      }
    }

    /// @brief Copy of the elements of other
    /// @param other Vector to copy
    fixed_capacity_vector(const fixed_capacity_vector& other) {
      for (auto const& x : other) {
        push_back(x);
      }
    }

    /// @brief Replaces the elements with copies of those of other
    /// @param other Vector to copy
    /// @return This vector
    fixed_capacity_vector& operator= (const fixed_capacity_vector& other) {
      if (this != &other) {
        m_size = 0;
        for (auto const& x : other) {
          push_back(x);
        }
      }
      return *this;
    }

    /// @brief Appends a copy of x
    /// @param x Element
    /// @throws std::length_error if the vector is full
    void push_back(const T& x) {
      check_room();
      new (&m_storage.items[m_size]) T(x);
      ++m_size;
    }

    /// @brief Appends a value-initialised element
    /// @return The new element
    /// @throws std::length_error if the vector is full
    T& emplace_back() {
      check_room();
      T* const p = new (&m_storage.items[m_size]) T{};
      ++m_size;
      return *p;
    }

    /// @return Number of elements
    std::size_t size() const { return m_size; }
    /// @return Whether there are no elements
    bool empty() const { return m_size == 0; }
    /// @return Largest number of elements, N
    static constexpr std::size_t capacity() { return N; }

    /// @param i Index, i < size()
    /// @return Element i
    T& operator[] (std::size_t i) { return m_storage.items[i]; }
    /// @param i Index, i < size()
    /// @return Element i
    const T& operator[] (std::size_t i) const { return m_storage.items[i]; }
    /// @return Last element; the vector must not be empty
    T& back() { return m_storage.items[m_size - 1]; }
    /// @return Last element; the vector must not be empty
    const T& back() const { return m_storage.items[m_size - 1]; }

    /// @return Pointer to the first element
    T* begin() { return m_storage.items; }
    /// @return Pointer past the last element
    T* end() { return m_storage.items + m_size; }
    /// @return Pointer to the first element
    const T* begin() const { return m_storage.items; }
    /// @return Pointer past the last element
    const T* end() const { return m_storage.items + m_size; }

   private:
    /// Throws std::length_error if the vector is full
    void check_room() const {
      if (m_size == N) {
        fixed_capacity_exceeded(N);
      }
    }

    /// Storage of N elements that are not constructed until added
    union storage {
      storage() {}
      T items[N]; ///< The first m_size are in use
    } m_storage;
    std::size_t m_size{0}; ///< Number of elements
  };

  /**
   * @brief One component of the energy-loss model of a layer: the ionisation and a discrete fraction of the energy.
   *
   * Along the motion the component first loses energy by ionisation, ionisation_energy_loss() integrated through the
   * layer, then keeps the fraction z of the energy left, E_out = z E_in, with mean `kept_fraction` and variance
   * `kept_fraction_variance` (the form of a Bethe-Heitler component of the bremsstrahlung, issue 174). Against the
   * motion the step is inverted: the energy is divided by the mean of z, then the ionisation loss is given back. With
   * kept_fraction = 1 and kept_fraction_variance = 0 (the default) the component is the ionisation only, as for every
   * particle today. The ionisation is the same for all components: they differ only in the weight and in z.
   *
   * See docs/kalman/propagation.md, section "Mixture of energy-loss components".
   */
  struct energy_loss_component {
    double weight;                     ///< Weight in the mixture: positive and finite; the weights of a model sum to 1
    double kept_fraction{1.};          ///< Mean of z = E_out / E_in of the discrete loss along the motion; positive
    double kept_fraction_variance{0.}; ///< Variance of z; zero or positive
  };

  /// Energy-loss model of a layer: a mixture of at most max_energy_loss_components components.
  using energy_loss_mixture = fixed_capacity_vector<energy_loss_component, max_energy_loss_components>;

  /**
   * @brief Smallest mass of a particle hypothesis that the material effects support, 10 MeV.
   *
   * The energy loss of the library is that of heavy charged particles: Bethe-Bloch with the maximum energy transfer to
   * a free electron of a distinguishable particle, the Bohr variance, and no bremsstrahlung. For electrons and positrons
   * none of this holds: their collisions with the atomic electrons follow the Moller and Bhabha cross sections, and
   * their radiative loss, which scales as (m_e / M)^2, dominates above a critical energy of a few tens of MeV in the
   * materials of the tracker. Their model is issue 174.
   *
   * No physical charged particle lies between the electron (0.511 MeV) and the muon (105.66 MeV, the lightest particle
   * the model is meant for), so any threshold between them separates the two; 10 MeV is close to their geometric mean
   * (7.3 MeV), with a margin of a factor of 10 on the muon side and of 20 on the electron side, where the radiative loss
   * is already suppressed by (m_e / M)^2 < 3e-3. It also rejects the light entries of the particle table that are not
   * tracks (u and d quarks and diquarks, the diffractive states of mass 0).
   */
  inline constexpr double s_min_heavy_particle_mass = 10. * CLHEP::MeV;

  /**
   * @brief Reject a particle hypothesis outside the energy-loss model of the library.
   *
   * Called where the model is chosen (energy_loss_model(), the material steps) and, so that the error comes before any
   * computation, at the entry of propagate() with material and of daf_fit(), hence of every fit of a session.
   *
   * @param hyp    Particle hypothesis
   * @param caller Name of the calling function, for the message
   * @throws std::invalid_argument if hyp.mass < s_min_heavy_particle_mass: electrons and positrons are rejected until
   *         their energy-loss model exists (issue 174). A NaN mass is not rejected here: the checks of the validity of
   *         the hypothesis (abs_charge > 0, mass >= 0) report it.
   */
  void check_energy_loss_hypothesis(const particle_hypothesis& hyp, const char* caller);

  /**
   * @brief Energy-loss model of a path through a layer, as a mixture of components.
   * @param hyp    Particle hypothesis
   * @param l      Layer
   * @param length Path length in the material [mm]
   * @return Today one component of weight 1, the ionisation with no discrete fraction, whatever the arguments: every
   *         particle supported today has one component.
   * @throws std::invalid_argument if the hypothesis is lighter than s_min_heavy_particle_mass
   *         (check_energy_loss_hypothesis()): electrons and positrons until issue 174.
   *
   * The bremsstrahlung of e+- (issue 174) is the next process: its Bethe-Heitler mixture, a function of length / X0,
   * will be returned here for electrons and positrons, each component with the ionisation, and the rejection of light
   * hypotheses will be lifted for them. The arguments are those that such a process needs.
   *
   * See docs/kalman/propagation.md, section "Mixture of energy-loss components".
   */
  energy_loss_mixture energy_loss_model(const particle_hypothesis& hyp, const sand::material_layer& l, double length);

  /**
   * @brief Whether a propagation from z_from to z_to goes along the motion of the particle.
   * @param direction Sign of p_z of the particle
   * @param z_from    Starting plane [mm]
   * @param z_to      Target plane [mm]
   * @return +1 if sign(z_to - z_from) == direction (the particle loses energy), -1 otherwise (backward fit or
   *         smoother: the particle gains the energy it lost).
   */
  int energy_loss_sign(int direction, double z_from, double z_to);

  /// Outcome of implicit_midpoint_energy().
  enum class midpoint_status {
    converged,    ///< The iteration converged: the energy is the solution
    stopped,      ///< The particle stops in the layer (dE/dx not positive or energy below the mass)
    not_converged ///< The iteration reached its maximum number of iterations without converging
  };

  /// Solution of the implicit midpoint equation of the energy loss in a layer: see implicit_midpoint_energy().
  struct midpoint_solution {
    double energy{0};                                 ///< Energy after the layer [MeV]; meaningful only if converged
    int iterations{0};                                ///< Number of fixed-point iterations done
    midpoint_status status{midpoint_status::stopped}; ///< Whether the energy is the solution
  };

  /**
   * @brief Energy after a layer from the ionisation alone: the implicit midpoint equation of material_step_mixture().
   * @param energy    Energy before the layer [MeV]
   * @param hyp       Particle hypothesis
   * @param l         The layer
   * @param length    Path length in the material [mm]
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @return The energy E1 that solves E1 = E0 - loss_sign * length * dE/dx(Em), Em = (E0 + E1) / 2, dE/dx being the
   *         rate of ionisation_energy_loss(), with the number of iterations; or the status stopped if dE/dx is not
   *         positive and finite or the energy falls to the mass, or not_converged if the fixed-point iteration does not
   *         converge within its maximum number of iterations (200). Both are treated by the material step as a
   *         particle that stops: no result.
   * @throws std::invalid_argument if hyp.abs_charge is not positive or hyp.mass is negative or NaN, as propagate(), or
   *         below s_min_heavy_particle_mass (check_energy_loss_hypothesis()).
   *
   * The fixed-point iteration starts from the explicit step E0 - loss_sign * length * dE/dx(E0) and stops when two
   * successive iterates differ by less than 1e-14 E0. It converges when the contraction factor length |f'| / 2 at the
   * solution is below 1 (f' = d(dE/dx)/dE): in a few iterations in thin layers, more slowly near the end of the range,
   * where the explicit start overshoots.
   *
   * See docs/kalman/propagation.md, section "Material effects".
   */
  midpoint_solution implicit_midpoint_energy(double energy, const particle_hypothesis& hyp,
                                             const sand::material_layer& l, double length, int loss_sign);

  namespace detail {
    /**
     * @brief The fixed-point iteration of implicit_midpoint_energy() with a given maximum number of iterations, so that
     * the tests can reach the limit; implicit_midpoint_energy() and the material step use 200.
     * @param energy         Energy before the layer [MeV]
     * @param hyp            Particle hypothesis, not checked: abs_charge > 0 and mass >= 0
     * @param l              The layer
     * @param length         Path length in the material [mm]
     * @param loss_sign      +1 to lose energy, -1 to gain it
     * @param max_iterations Maximum number of iterations
     * @return As implicit_midpoint_energy()
     */
    midpoint_solution midpoint_iteration(double energy, const particle_hypothesis& hyp, const sand::material_layer& l,
                                         double length, double loss_sign, int max_iterations);
  } // namespace detail

  /// Effect of a layer on the state: output of material_step(), and of each component of material_step_mixture().
  struct material_effects {
    vector_t par;            ///< State parameters after the layer (only q/p changes)
    matrix_t F;              ///< Jacobian d(par out)/d(par in): identity except the q/p row
    sym_matrix_t noise;      ///< Process noise Q: multiple scattering on the slopes, energy-loss fluctuations on q/p
    double energy_change{0}; ///< E_out - E_in [MeV], negative for a loss
    /// Variance of the energy loss in the layer [MeV^2]: energy_loss::variance at Em, plus Ec^2 var(z) for a component
    /// with a kept fraction; the variance of the mixture after reduce_material_mixture()
    double energy_variance{0};
  };

  /// One component of the effect of a layer: its weight and its effect, or nothing if the particle stops in the layer.
  struct material_component {
    double weight;                           ///< Weight of the energy-loss component; positive and finite
    std::optional<material_effects> effects; ///< Effect on the state; nothing if the component stops in the layer
  };

  /// Effect of a layer as a mixture: one material_component for each component of the energy-loss model.
  using material_mixture = fixed_capacity_vector<material_component, max_energy_loss_components>;

  /**
   * @brief Effect of one thin layer on the state, for each component of an energy-loss model: energy loss on q/p,
   * its fluctuations as noise on q/p and multiple scattering noise on the slopes.
   * @param par       State parameters at the layer
   * @param l         The layer
   * @param hyp       Particle hypothesis: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @param model     Energy-loss model of the path through the layer at the slopes of par, normally
   *                  energy_loss_model(hyp, l, layer_path_length(l, par[TX], par[TY]))
   * @param ms        Thickness of the track for the logarithm of the Highland formula (scattering_context)
   * @return One component for each component of the model, in the same order and with the same weight; the effects
   *         of a component are nothing if the particle stops in the layer with that component, or if the implicit
   *         midpoint iteration does not converge for it (implicit_midpoint_energy()).
   * @throws std::invalid_argument if hyp.abs_charge is not positive or hyp.mass is negative or NaN, as propagate(); if
   *         hyp.mass is below s_min_heavy_particle_mass (check_energy_loss_hypothesis()); if the model is empty, or
   *         one of its components has a weight that is not positive and finite, a kept fraction that is not positive
   *         and finite or a negative or not finite variance of it; if ms is not valid (check_scattering_context()).
   *
   * For each component, the energy after the continuous part solves E1 = E0 - loss_sign * L * dE/dx(Em) with
   * Em = (E0 + E1) / 2 (implicit midpoint, implicit_midpoint_energy()), dE/dx being the rate of
   * ionisation_energy_loss(). The scheme is
   * symmetric: losing and then gaining the energy in the same layer returns the initial energy to the precision of
   * the iteration, so a forward and a backward propagation are exact inverses. The kept fraction z multiplies the
   * energy after the continuous part along the motion (loss_sign = +1); against the motion the energy is first divided
   * by z, so that the inverse property holds for it too. The new q/p is sign(q) |q| / p1. A track with q/p = 0 (infinite
   * momentum) is left unchanged and gets no noise.
   *
   * The energy-loss fluctuations add to the noise Q(q/p, q/p) = (d(q/p)/dE)^2 var(E), with var(E) the variance of
   * ionisation_energy_loss() and d(q/p)/dE = -q E / p^3, both at the midpoint Em. Since Em is the same for the two directions, a
   * forward and a backward step through the layer add the same noise, whatever loss_sign. The variance of z adds
   * (d(q/p)/dE)^2 Ec^2 var(z) at the output energy, Ec being the energy to which z applies, propagated through the
   * continuous part against the motion.
   *
   * Multiple scattering is the same for all components: the Highland angle at the mean midpoint momentum of the
   * components that do not stop, weighted by their weights (for one component, its own midpoint momentum), with the
   * logarithm on the thickness of the track, highland_theta0(pm, hyp, L, X0, ms.track_thickness). Since the midpoint
   * and T are the same for the two directions, a forward and a backward step through the layer add the same
   * scattering noise.
   *
   * The q/p row of the Jacobian is analytic given dE/dx and its derivative with respect to the energy, which is
   * taken by central differences:
   *   dE1/dE0 = (1 - s L f'/2) / (1 + s L f'/2),  dE1/dL = -s f / (1 + s L f'/2),  f = dE/dx(Em), f' = df/dE,
   * multiplied by z (along the motion) or divided by z (against it, dE1/dE0 only), then d(q/p)/dE = -q E / p^3 (q
   * signed, so |q| cancels in d(q/p)_1/d(q/p)_0) and dL/dtx = thickness * tx / N.
   *
   * See docs/kalman/propagation.md, sections "Material effects" and "Mixture of energy-loss components".
   */
  material_mixture material_step_mixture(const vector_t& par, const sand::material_layer& l,
                                         const particle_hypothesis& hyp, int loss_sign,
                                         const energy_loss_mixture& model, const scattering_context& ms);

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
   * @param hyp       Particle hypothesis: p = |q| / |q/p|, and the mass and |q| of Highland and Bethe-Bloch
   * @param loss_sign +1 to lose energy, -1 to gain it (see energy_loss_sign())
   * @param ms        Thickness of the track for the logarithm of the Highland formula (scattering_context)
   * @return reduce_material_mixture() of material_step_mixture() with energy_loss_model(hyp, l, L), L =
   *         layer_path_length(l, par[TX], par[TY]): the new parameters, Jacobian and noise, or nothing if the particle
   *         stops in the layer or the implicit midpoint iteration does not converge. With one component (every
   *         particle supported today) they are those of that component.
   * @throws std::invalid_argument if hyp.abs_charge is not positive or hyp.mass is negative or NaN, as propagate(), or
   *         below s_min_heavy_particle_mass (check_energy_loss_hypothesis()); if ms is not valid
   *         (check_scattering_context()).
   *
   * See material_step_mixture() for the step and docs/kalman/propagation.md, section "Material effects".
   */
  std::optional<material_effects> material_step(const vector_t& par, const sand::material_layer& l,
                                                const particle_hypothesis& hyp, int loss_sign,
                                                const scattering_context& ms);

} // namespace sand::tracker::kalman
