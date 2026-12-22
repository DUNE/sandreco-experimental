#pragma once

#include <kalman/daf.hpp>
#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/propagator.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <optional>

/**
 * @file session.hpp
 * @brief Working instance of the track fit for one caller: field probe, calibration, propagation and fit settings.
 */

namespace sand::tracker::kalman {

  /**
   * @brief Working instance of the track fit for one caller: it holds the lookup state and the settings that the
   * operations need, and does the operations that use the field, the material or the calibration.
   *
   * A session holds its own sand::field_probe, optionally its own sand::material_probe, and copies of the
   * reconstruction calibration, of the propagation settings and of the settings of the deterministic annealing
   * filter. propagate(), wire_time() and fit() are the
   * free functions of the library (propagate(), wire_time(), daf_fit()) with these arguments. The operations that use
   * neither the field nor the calibration (wire_position(), update(), smooth()) stay free functions.
   *
   * \par Particle hypothesis
   * The session holds no particle hypothesis: propagate() takes it as an argument, and fit() takes it from the track
   * (track::hypothesis). The same session fits tracks with different hypotheses.
   *
   * \par Material
   * A session made by engine::make_session() holds a material probe of the material of the engine (its
   * "material_model" key), or no material for "none". propagate(in, z_target, hyp) and fit(trk, seed) use the
   * material of the session; without material they propagate in the field only, exactly as the field-only
   * sand::tracker::kalman::propagate() (and fit() as daf_fit() with an empty sand::fixed_material_budget).
   *
   * The overloads that take a sand::material_probe use the material given by the caller instead, and ignore that of
   * the session: tests and studies use them with a sand::fixed_material_budget. The caller keeps that probe, bound to
   * a sand::material_budget, with the same rules as the session (one per caller and per thread, not outliving the
   * budget).
   *
   * \par Traversed radiation lengths for multiple scattering
   * The Highland formula takes its logarithm on the radiation lengths T traversed by the track (highland_theta0()),
   * computed from the material with sand::material_probe::radiation_lengths(). fit() computes T once per track, along
   * the seed line from the first to the last site (daf_fit()). propagate() takes T of that propagation: the material
   * from the plane of the input state to z_target, along the straight line of the input state.
   *
   * In a job, sessions are made by sand::tracker::kalman::engine::make_session(), with the field of sand::geoinfo and
   * the configuration of the engine. Without the engine, for instance in a standalone test, a session can be built
   * directly from any probe and settings.
   *
   * \par One per module and per thread
   * The probe is lookup state, so a session must not be used from several threads at once, and it is not shared
   * between modules. Each module keeps its own session as a member and makes it at the first event. A session can be
   * moved but not copied, as sand::field_probe.
   *
   * \par Lifetime
   * The probes refer to the field and to the material budget they are bound to: a session must not outlive the object
   * that owns the field (for the field of a job, sand::geoinfo), nor the material budget, nor, when made by
   * make_session(), the engine, which owns its material budget. They are global data of the job.
   *
   * \par Unbound session
   * A default-constructed or moved-from session is unbound: operator bool returns false, has_material() returns
   * false, and propagate(), fit(), calibration(), propagator_settings() and daf_settings() throw. wire_time() throws
   * too, since it needs the calibration. Moving a session moves both probes: the source has neither.
   *
   * In a process:
   * \code{.cpp}
   * #include <kalman_engine/engine.hpp>
   * #include <kalman_bridge/hypothesis.hpp>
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
   * auto const result = m_kf.fit(trk, seed); // with the material of the engine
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
     * @brief Session with its field probe, no material and copies of the settings.
     * @param probe Field probe, moved into the session; it must be bound
     * @param prop  Runge-Kutta settings
     * @param cal   Reconstruction calibration
     * @param daf   Settings of the deterministic annealing filter, used by fit(); not checked: the settings pass their checks (the engine checks them on its configuration), as
     *              daf_fit() requires
     * @throws std::invalid_argument if the probe is unbound
     */
    session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal, const daf_config& daf);

    /**
     * @brief Session with its field probe, its material probe and copies of the settings.
     * @param probe    Field probe, moved into the session; it must be bound
     * @param material Material probe, moved into the session; it must be bound
     * @param prop     Runge-Kutta settings
     * @param cal      Reconstruction calibration
     * @param daf      Settings of the deterministic annealing filter, used by fit(); not checked: the settings pass their checks (the engine checks them on its configuration), as
     *                 daf_fit() requires
     * @throws std::invalid_argument if either probe is unbound
     */
    session(sand::field_probe probe, sand::material_probe material, const propagator_config& prop,
            const reco_calibration& cal, const daf_config& daf);

    ~session();

    /// Move; the source is left unbound
    session(session&&) noexcept;
    /// Move assignment; the source is left unbound
    session& operator= (session&&) noexcept;
    session(const session&)             = delete;
    session& operator= (const session&) = delete;

    /**
     * @brief Propagate a state to the plane z_target with the probes and the settings of the session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight and, with material, energy loss and scattering angle
     * @return As the material overload of sand::tracker::kalman::propagate() with the material probe of the session
     *         and the radiation lengths of this propagation (see Traversed radiation lengths above); without material
     *         (has_material() false), as the field-only sand::tracker::kalman::propagate()
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate(): with
     *         material, std::invalid_argument for a hypothesis lighter than s_min_heavy_particle_mass (electrons and
     *         positrons until issue 174); without material the energy loss is not used, and the hypothesis needs only
     *         abs_charge > 0 and mass >= 0 (a precondition, particle_hypothesis)
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp);

    /**
     * @brief Propagate a state to the plane z_target through the material, with the probe and the settings of the
     * session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight, energy loss and scattering angle
     * @param material Material probe, given by the caller; the material of the session is not used
     * @return As the material overload of sand::tracker::kalman::propagate(), with the radiation lengths of this
     *         propagation in the material of the caller
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate()
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                sand::material_probe& material);

    /**
     * @brief Propagate a state to the plane z_target in the field only, with the field probe and the Runge-Kutta
     * settings of the session, whether or not the session has a material.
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
     * @brief Fit a track with the deterministic annealing filter, with the probes and the settings of the session.
     * @param trk  Track: hypothesis and sites are the input, fit is overwritten with the result
     * @param seed Seed (prior) with its covariance
     * @param dir  Direction of the fit: sites given along the motion (the default) or against it, as in daf_fit()
     * @return As sand::tracker::kalman::daf_fit() with the material probe of the session; without material
     *         (has_material() false), as daf_fit() with an empty sand::fixed_material_budget. trk.fit is valid only if
     *         the outcome is ok.
     * @throws std::logic_error if the session is unbound; std::invalid_argument, as daf_fit(), for a hypothesis
     *         lighter than s_min_heavy_particle_mass (electrons and positrons until issue 174), with or without
     *         material
     *
     * Not const: the probes of the session keep lookup state. The particle hypothesis is the one of the track.
     */
    daf_outcome fit(track& trk, const state& seed, fit_direction dir = fit_direction::along_motion);

    /**
     * @brief Fit a track with the deterministic annealing filter, with the field probe and the settings of the session
     * and the material given by the caller.
     * @param trk      Track: hypothesis and sites are the input, fit is overwritten with the result
     * @param seed     Seed (prior) with its covariance
     * @param material Material probe, given by the caller; the material of the session is not used
     * @param dir      Direction of the fit: sites given along the motion (the default) or against it, as in daf_fit()
     * @return As sand::tracker::kalman::daf_fit(): trk.fit is valid only if the outcome is ok
     * @throws std::logic_error if the session is unbound; std::invalid_argument, as daf_fit(), for a hypothesis
     *         lighter than s_min_heavy_particle_mass (electrons and positrons until issue 174)
     *
     * Not const: the probe of the session keeps lookup state. The particle hypothesis is the one of the track.
     */
    daf_outcome fit(track& trk, const state& seed, sand::material_probe& material,
                    fit_direction dir = fit_direction::along_motion);

    /**
     * @brief Predicted TDC time for a wire, with the calibration of the session.
     * @param s    State on the wire plane
     * @param w    Wire
     * @param side Left-right hypothesis: +1 or -1
     * @return As sand::tracker::kalman::wire_time()
     * @throws std::logic_error if the session is unbound
     */
    prediction wire_time(const state& s, const wire_geometry& w, int side) const;

    /**
     * @brief Reconstruction calibration of the session.
     * @throws std::logic_error if the session is unbound
     */
    const reco_calibration& calibration() const;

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

    /// Whether the session is bound, that is whether its field probe is
    explicit operator bool() const { return static_cast<bool>(m_probe); }

    /// Whether the session has a material of its own, used by propagate(in, z_target, hyp) and fit(trk, seed)
    bool has_material() const { return static_cast<bool>(m_material); }

   private:
    /// Throw std::logic_error if the session is unbound
    void check_bound() const;

    // Lookup state of this session
    sand::field_probe m_probe;       ///< Field lookup of this session
    sand::material_probe m_material; ///< Material lookup of this session; unbound if the session has no material

    propagator_config m_propagator; ///< Runge-Kutta settings (copy)
    reco_calibration m_calibration; ///< Reconstruction calibration (copy)
    daf_config m_daf;               ///< Settings of the deterministic annealing filter (copy)
  };

} // namespace sand::tracker::kalman
