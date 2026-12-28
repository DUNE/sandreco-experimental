#pragma once

#include "daf.hpp"
#include "material.hpp"
#include "measurement.hpp"
#include "particle.hpp"
#include "propagator.hpp"
#include "state.hpp"
#include "track.hpp"

#include <magnetic_field/magnetic_field.hpp>

#include <optional>

/**
 * @file session.hpp
 * @brief Working instance of the track fit for one caller: field, material, calibration, propagation and fit settings.
 */

namespace sand::tracker::kalman {

  /**
   * @brief Working instance of the track fit for one caller: it holds the settings that the operations
   * need, and does the operations that use the field, the material or the calibration.
   *
   * A session refers to the magnetic field and to the material, and holds copies of the
   * reconstruction calibration, of the propagation settings and of the settings of the deterministic annealing
   * filter. propagate() and fit() are the free functions of the library (propagate(), daf_fit()) with these
   * arguments. The other operations (wire_position(), wire_time(), update(), smooth()) stay free functions; wire_time()
   * takes the calibration, which calibration() returns.
   *
   * \par Particle hypothesis
   * The session holds no particle hypothesis: propagate() takes it as an argument, and fit() takes it from the track
   * (track::hypothesis). The same session fits tracks with different hypotheses.
   *
   * \par Material
   * A session made by engine::make_session() has the material of sand::tracker::tracker_material. The overloads that
   * take a sand::material_model use the material given by the caller instead.
   *
   * \par Traversed radiation lengths for multiple scattering
   * The Highland formula takes its logarithm on the radiation lengths T traversed by the track (highland_theta0()),
   * computed from the material with sand::material_model::radiation_lengths(). fit() computes T once per track, along
   * the seed line from the first to the last site (daf_fit()). propagate() takes T of that propagation: the material
   * from the plane of the input state to z_target, along the straight line of the input state.
   *
   * In a job, sessions are made by sand::tracker::kalman::engine::make_session(), with the field of sand::geoinfo and
   * the configuration of the engine. Without the engine, for instance in a standalone test, a session can be built
   * directly from any field and settings.
   *
   * \par One per module and per thread
   * Each module keeps its own session as a member and makes it at the first event. A session can be moved but not
   * copied.
   *
   * \par Lifetime
   * A session refers to the field and to the material, and must not outlive them. They are global data of the job.
   *
   * \par Unbound session
   * A default-constructed or moved-from session is unbound: operator bool returns false, and propagate(), fit(),
   * calibration(), propagator_settings() and daf_settings() throw. The source of a move has neither
   * field nor material.
   *
   * In a process:
   * \code{.cpp}
   * #include <kalman_engine/engine.hpp>
   * #include <kalman_engine/kalman_bridge/hypothesis.hpp>
   *
   * sand::tracker::kalman::session m_kf; // a member of the process, unbound
   * ...
   * if (!m_kf) {
   *   m_kf = instance<sand::tracker::kalman::engine>().make_session();
   * }
   * auto const hyp  = hypothesis_from_pdg(instance<sand::particle_table>(), 13);
   * auto const prop = m_kf.propagate(current, w.z(), hyp);
   *
   * sand::tracker::kalman::track trk;
   * trk.hypothesis    = hyp;
   * trk.sites         = ...; // candidates on each wire plane, ordered along the motion
   * auto const result = m_kf.fit(trk, seed); // with the material of the job
   * if (result.ok()) {
   *   ... // trk.fit: smoothed states, weights, chi2, ndf
   * }
   *
   * // A track that stops: sites from the last to the first along the motion, seed on the last one
   * auto const back = m_kf.fit(stopping, end_seed, sand::tracker::kalman::fit_direction::against_motion);
   * \endcode
   *
   * See docs/kalman/daf.md, and docs/kalman/usage.md, section "Engine and session".
   */
  class session {
   public:
    /// Unbound session, to be assigned from engine::make_session()
    session();

    /**
     * @brief Session with a field, a material and copies of the settings.
     * @param field    Magnetic field, not owned
     * @param material Material, not owned; without layers for a session without material
     * @param prop     Runge-Kutta settings
     * @param cal      Reconstruction calibration
     * @param daf      Settings of the deterministic annealing filter, used by fit(); not checked: the settings pass their checks (the engine checks them on its configuration), as
     *                 daf_fit() requires
     */
    session(const sand::magnetic_field& field, const sand::material_model& material, const propagator_config& prop,
            const wire_calibration& cal, const daf_config& daf);

    ~session();

    /// Move; the source is left unbound
    session(session&&) noexcept;
    /// Move assignment; the source is left unbound
    session& operator= (session&&) noexcept;
    session(const session&)             = delete;
    session& operator= (const session&) = delete;

    /**
     * @brief Propagate a state to the plane z_target with the field, the material and the settings of the session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight and, with material, energy loss and scattering angle
     * @return As the material overload of sand::tracker::kalman::propagate() with the material of the session
     *         and the radiation lengths of this propagation (see Traversed radiation lengths above)
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate():
     *         std::invalid_argument for a hypothesis lighter than s_min_heavy_particle_mass (electrons and positrons
     *         until issue 174)
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp);

    /**
     * @brief Propagate a state to the plane z_target through the material, with the field and the settings of the
     * session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight, energy loss and scattering angle
     * @param material Material, given by the caller; the material of the session is not used
     * @return As the material overload of sand::tracker::kalman::propagate(), with the radiation lengths of this
     *         propagation in the material of the caller
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate()
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                const sand::material_model& material);

    /**
     * @brief Propagate a state to the plane z_target in the field only, with the field and the Runge-Kutta
     * settings of the session.
     *
     * For the quantities that take the state as exact and ignore the material, as the seed quality
     * (sand::tracker::seeding::seed_quality()): no energy loss, no multiple scattering, so any hypothesis with
     * abs_charge > 0 and mass >= 0 is accepted, a massless one included (time of flight at beta = 1).
     *
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight only
     * @return As the field-only sand::tracker::kalman::propagate()
     * @throws std::logic_error if the session is unbound; otherwise as the field-only
     *         sand::tracker::kalman::propagate()
     */
    std::optional<propagation_result> propagate_in_field(const state& in, double z_target,
                                                         const particle_hypothesis& hyp);

    /**
     * @brief Fit a track with the deterministic annealing filter, with the field, the material and the settings of
     * the session.
     * @param trk  Track: hypothesis and sites are the input, fit is overwritten with the result
     * @param seed Seed (prior) with its covariance
     * @param dir  Direction of the fit: sites given along the motion (the default) or against it, as in daf_fit()
     * @return As sand::tracker::kalman::daf_fit() with the material of the session: trk.fit is valid only if
     *         the outcome is ok
     * @throws std::logic_error if the session is unbound; std::invalid_argument, as daf_fit(), for a hypothesis
     *         lighter than s_min_heavy_particle_mass (electrons and positrons until issue 174)
     *
     * The particle hypothesis is the one of the track.
     */
    daf_outcome fit(track& trk, const state& seed, fit_direction dir = fit_direction::along_motion);

    /**
     * @brief Fit a track with the deterministic annealing filter, with the field and the settings of the session
     * and the material given by the caller.
     * @param trk      Track: hypothesis and sites are the input, fit is overwritten with the result
     * @param seed     Seed (prior) with its covariance
     * @param material Material, given by the caller; the material of the session is not used
     * @param dir      Direction of the fit: sites given along the motion (the default) or against it, as in daf_fit()
     * @return As sand::tracker::kalman::daf_fit(): trk.fit is valid only if the outcome is ok
     * @throws std::logic_error if the session is unbound; std::invalid_argument, as daf_fit(), for a hypothesis
     *         lighter than s_min_heavy_particle_mass (electrons and positrons until issue 174)
     *
     * The particle hypothesis is the one of the track.
     */
    daf_outcome fit(track& trk, const state& seed, const sand::material_model& material,
                    fit_direction dir = fit_direction::along_motion);

    /**
     * @brief Reconstruction calibration of the session.
     * @throws std::logic_error if the session is unbound
     */
    const wire_calibration& calibration() const;

    /**
     * @brief Runge-Kutta settings of the session.
     * @throws std::logic_error if the session is unbound
     */
    const propagator_config& propagator_settings() const;

    /**
     * @brief Settings of the deterministic annealing filter of the session.
     * @throws std::logic_error if the session is unbound
     */
    const daf_config& daf_settings() const;

    /// Whether the session is bound, that is whether it has a field
    explicit operator bool() const { return m_field != nullptr; }

   private:
    /// Throw std::logic_error if the session is unbound
    void check_bound() const;

    const sand::magnetic_field* m_field = nullptr; ///< Field, not owned; null if the session is unbound
    const sand::material_model* m_material = nullptr; ///< Material, not owned; null if the session is unbound

    propagator_config m_propagator; ///< Runge-Kutta settings (copy)
    wire_calibration m_calibration; ///< Reconstruction calibration (copy)
    daf_config m_daf;               ///< Settings of the deterministic annealing filter (copy)
  };

} // namespace sand::tracker::kalman
