#pragma once

#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/propagator.hpp>
#include <kalman/state.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <optional>

/**
 * @file session.hpp
 * @brief Working instance of the track fit for one caller: field probe, calibration and propagation settings.
 */

namespace sand::tracker::kalman {

  /**
   * @brief Working instance of the track fit for one caller: it holds the lookup state and the settings that the
   * operations need, and does the operations that use the field or the calibration.
   *
   * A session holds its own sand::field_probe, a copy of the reconstruction calibration and a copy of the propagation
   * settings. propagate() and wire_time() are the free functions of the library with these arguments. The operations
   * that use neither the field nor the calibration (wire_position(), update(), smooth()) stay free functions.
   *
   * \par Material
   * The material is given by the caller: propagate() has an overload that takes a material_budget, which has no lookup
   * state (crossed_layers() is const) and is not held by the session. When the material comes from the geometry, its
   * lookup state (a material probe) will be held by the session next to the field probe.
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
   * A default-constructed or moved-from session is unbound: operator bool returns false, and propagate(),
   * calibration() and propagator_settings() throw. wire_time() throws too, since it needs the calibration.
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
   * \endcode
   *
   * See docs/kalman_filter.md, section "3.1 Engine and session".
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
     * @throws std::invalid_argument if the probe is unbound
     */
    session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal);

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
                                                const material_budget& material);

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

    /// Whether the session is bound, that is whether its field probe is
    explicit operator bool() const { return static_cast<bool>(m_probe); }

   private:
    /// Throw std::logic_error if the session is unbound
    void check_bound() const;

    // Lookup state of this session. The material is given by the caller as a material_budget, which has no lookup
    // state; when the material comes from the geometry, its probe will be held here, next to the field probe.
    sand::field_probe m_probe; ///< Field lookup of this session

    propagator_config m_propagator; ///< Runge-Kutta settings (copy)
    reco_calibration m_calibration; ///< Reconstruction calibration (copy)
  };

} // namespace sand::tracker::kalman
