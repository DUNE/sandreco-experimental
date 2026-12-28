#include "session.hpp"

#include <stdexcept>
#include <utility>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  namespace {
    /// Radiation lengths of the propagation of in to z_target, along the straight line of in
    double propagation_radiation_lengths(const sand::material_model& material, const state& in, double z_target) {
      return material.radiation_lengths(in.position(), direction_of_motion(in), z_target);
    }
  } // namespace

  // Unbound: there is no field and the settings are zero (no temperatures for the DAF), which propagate() and
  // daf_fit() would reject anyway.
  session::session() : m_propagator{}, m_calibration{}, m_daf{} {}

  session::session(const sand::magnetic_field& field, const sand::material_model& material,
                   const propagator_config& prop, const wire_calibration& calibration, const daf_config& daf)
    : m_field(&field), m_material(&material), m_propagator(prop), m_calibration(calibration), m_daf(daf) {}

  session::~session() = default;

  session::session(session&& other) noexcept : session() { *this = std::move(other); }

  session& session::operator= (session&& other) noexcept {
    m_field       = std::exchange(other.m_field, nullptr);
    m_material    = std::exchange(other.m_material, nullptr);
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
                                                       const sand::particle& particle) {
    check_bound();
    return propagate(in, z_target, particle, *m_material);
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target, const sand::particle& particle,
                                                       const sand::material_model& material) {
    check_bound();
    double const t = propagation_radiation_lengths(material, in, z_target);
    return kalman::propagate(in, z_target, particle, *m_field, material, t, m_propagator);
  }

  std::optional<propagation_result> session::propagate_in_field(const state& in, double z_target,
                                                                const sand::particle& particle) {
    check_bound();
    return kalman::propagate(in, z_target, particle, *m_field, m_propagator);
  }

  daf_outcome session::fit(track& trk, const state& seed, fit_direction dir) {
    check_bound();
    return fit(trk, seed, *m_material, dir);
  }

  daf_outcome session::fit(track& trk, const state& seed, const sand::material_model& material, fit_direction dir) {
    check_bound();
    return daf_fit(trk, seed, *m_field, material, m_calibration, m_propagator, m_daf, dir);
  }

  const wire_calibration& session::calibration() const {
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
