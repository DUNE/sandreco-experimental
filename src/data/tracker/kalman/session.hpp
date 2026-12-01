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
   * operations need, and does the operations that use the field or the calibration.
   *
   * A session holds its own sand::field_probe and copies of the reconstruction calibration, of the propagation
   * settings and of the settings of the deterministic annealing filter. propagate(), wire_time() and fit() are the
   * free functions of the library (propagate(), wire_time(), daf_fit()) with these arguments. The operations that use
   * neither the field nor the calibration (wire_position(), update(), smooth()) stay free functions.
   *
   * \par Particle hypothesis
   * The session holds no particle hypothesis: propagate() takes it as an argument, and fit() takes it from the track
   * (track::hypothesis). The same session fits tracks with different hypotheses.
   *
   * \par Material
   * The material is given by the caller: propagate() has an overload that takes a sand::material_probe, and fit()
   * takes one too. The caller keeps the probe, bound to a sand::material_budget, with the same rules as the session
   * (one per caller and per thread, not outliving the budget). The session will hold its own material probe, next to
   * the field probe, when the engine has a material of its own (the material from the tracker stations of
   * sand::geoinfo); until then it holds none.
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
   * The probe refers to the field it is bound to: a session must not outlive the object that owns the field (for the
   * field of a job, sand::geoinfo) nor, when made by make_session(), the engine. Both are global data of the job.
   *
   * \par Unbound session
   * A default-constructed or moved-from session is unbound: operator bool returns false, and propagate(), fit(),
   * calibration(), propagator_settings() and daf_settings() throw. wire_time() throws too, since it needs the
   * calibration.
   *
   * In a process:
   * \code{.cpp}
   * #include <kalman/engine.hpp>
   * #include <kalman/hypothesis.hpp>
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
   * auto const result = m_kf.fit(trk, seed, material); // material: a sand::material_probe kept by the process
   * if (result.ok()) {
   *   ... // trk.fit: smoothed states, weights, chi2, ndf
   * }
   * \endcode
   *
   * See docs/kalman_filter.md, sections "2.11 Deterministic annealing filter" and "3.1 Engine and session".
   */
  class session {
   public:
    /// Unbound session, to be assigned from engine::make_session()
    session();

    /**
     * @brief Session with its probe and copies of the settings.
     * @param probe Field probe, moved into the session; it must be bound
     * @param prop  Runge-Kutta settings
     * @param cal   Reconstruction calibration
     * @param daf   Settings of the deterministic annealing filter, used by fit(); checked by fit(), not here
     * @throws std::invalid_argument if the probe is unbound
     */
    session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal, const daf_config& daf);

    ~session();

    /// Move; the source is left unbound
    session(session&&) noexcept;
    /// Move assignment; the source is left unbound
    session& operator= (session&&) noexcept;
    session(const session&)             = delete;
    session& operator= (const session&) = delete;

    /**
     * @brief Propagate a state to the plane z_target with the probe and the settings of the session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis, used only for the time of flight
     * @return As sand::tracker::kalman::propagate()
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate()
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp);

    /**
     * @brief Propagate a state to the plane z_target through the material, with the probe and the settings of the
     * session.
     * @param in       Input state (its covariance is transported)
     * @param z_target Target plane [mm]
     * @param hyp      Particle hypothesis: time of flight, energy loss and scattering angle
     * @param material Material budget, given by the caller (the session holds no material)
     * @return As the material overload of sand::tracker::kalman::propagate()
     * @throws std::logic_error if the session is unbound; otherwise as sand::tracker::kalman::propagate()
     */
    std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                sand::material_probe& material);

    /**
     * @brief Fit a track with the deterministic annealing filter, with the probe and the settings of the session.
     * @param trk      Track: hypothesis and sites are the input, fit is overwritten with the result
     * @param seed     Seed (prior) with its covariance
     * @param material Material budget, given by the caller (the session holds no material)
     * @return As sand::tracker::kalman::daf_fit(): trk.fit is valid only if the outcome is ok
     * @throws std::logic_error if the session is unbound
     *
     * Not const: the probe of the session keeps lookup state. The particle hypothesis is the one of the track.
     */
    daf_outcome fit(track& trk, const state& seed, sand::material_probe& material);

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

   private:
    /// Throw std::logic_error if the session is unbound
    void check_bound() const;

    // Lookup state of this session. The material is given by the caller as a sand::material_probe; when the engine
    // has a material of its own, the material probe of the session will be held here, next to the field probe.
    sand::field_probe m_probe; ///< Field lookup of this session

    propagator_config m_propagator; ///< Runge-Kutta settings (copy)
    reco_calibration m_calibration; ///< Reconstruction calibration (copy)
    daf_config m_daf;               ///< Settings of the deterministic annealing filter (copy)
  };

} // namespace sand::tracker::kalman
