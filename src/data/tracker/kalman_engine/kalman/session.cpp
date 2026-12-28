#include "session.hpp"

#include <stdexcept>
#include <utility>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  namespace {
    /// The material of fit() for a session without material: no layers. Stateless and never modified, so one object
    /// serves every session and thread; each fit() binds its own probe to it.
    const sand::fixed_material_budget& no_material() {
      static sand::fixed_material_budget const budget({});
      return budget;
    }

    /// Radiation lengths traversed in a propagation outside a fit, for the logarithm of the Highland formula: the
    /// material crossed by that propagation, along the straight line of the starting state from its plane to z_target
    double propagation_radiation_lengths(sand::material_probe& material, const state& in, double z_target) {
      return material.radiation_lengths(in.position(), in.tx(), in.ty(), in.direction, z_target);
    }
  } // namespace

  // Unbound: there is no field and the settings are zero (no temperatures for the DAF), which propagate() and
  // daf_fit() would reject anyway.
  session::session() : m_propagator{}, m_calibration{}, m_daf{} {}

  session::session(const sand::magnetic_field& field, const propagator_config& prop, const reco_calibration& cal,
                   const daf_config& daf)
    : m_field(&field), m_propagator(prop), m_calibration(cal), m_daf(daf) {}

  session::session(const sand::magnetic_field& field, sand::material_probe material, const propagator_config& prop,
                   const reco_calibration& cal, const daf_config& daf)
    : session(field, prop, cal, daf) {
    if (!material) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::session: the material probe is unbound (for a session "
                                        "without material use the constructor without it)");
    }
    m_material = std::move(material);
  }

  session::~session() = default;

  session::session(session&& other) noexcept : session() { *this = std::move(other); }

  session& session::operator= (session&& other) noexcept {
    m_field       = std::exchange(other.m_field, nullptr);
    m_material    = std::move(other.m_material);
    m_propagator  = other.m_propagator;
    m_calibration = other.m_calibration;
    m_daf         = std::move(other.m_daf);
    return *this;
  }

  void session::check_bound() const {
    if (!m_field) {
      UFW_EXCEPT(std::logic_error, "sand::tracker::kalman::session: the session is unbound (make it with "
                                   "sand::tracker::kalman::engine::make_session())");
    }
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target,
                                                       const particle_hypothesis& hyp) {
    check_bound();
    if (m_material) {
      double const t = propagation_radiation_lengths(m_material, in, z_target);
      return kalman::propagate(in, z_target, hyp, *m_field, m_material, t, m_propagator);
    }
    return kalman::propagate(in, z_target, hyp, *m_field, m_propagator);
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                       sand::material_probe& material) {
    check_bound();
    double const t = propagation_radiation_lengths(material, in, z_target);
    return kalman::propagate(in, z_target, hyp, *m_field, material, t, m_propagator);
  }

  std::optional<propagation_result> session::propagate_in_field(const state& in, double z_target,
                                                                const particle_hypothesis& hyp) {
    check_bound();
    return kalman::propagate(in, z_target, hyp, *m_field, m_propagator);
  }

  daf_outcome session::fit(track& trk, const state& seed, fit_direction dir) {
    check_bound();
    if (m_material) {
      return daf_fit(trk, seed, *m_field, m_material, m_calibration, m_propagator, m_daf, dir);
    }
    sand::material_probe none(no_material());
    return daf_fit(trk, seed, *m_field, none, m_calibration, m_propagator, m_daf, dir);
  }

  daf_outcome session::fit(track& trk, const state& seed, sand::material_probe& material, fit_direction dir) {
    check_bound();
    return daf_fit(trk, seed, *m_field, material, m_calibration, m_propagator, m_daf, dir);
  }

  const reco_calibration& session::calibration() const {
    check_bound();
    return m_calibration;
  }

  const propagator_config& session::propagator_settings() const {
    check_bound();
    return m_propagator;
  }

  const daf_config& session::daf_settings() const {
    check_bound();
    return m_daf;
  }

} // namespace sand::tracker::kalman
