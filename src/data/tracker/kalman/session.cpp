#include <kalman/session.hpp>

#include <stdexcept>
#include <utility>

namespace sand::tracker::kalman {

  // Unbound: the probe is unbound and the settings are zero, which propagate() would reject anyway.
  session::session() : m_propagator{}, m_calibration{} {}

  session::session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal)
    : m_probe(std::move(probe)), m_propagator(prop), m_calibration(cal) {
    if (!m_probe) {
      throw std::invalid_argument("sand::tracker::kalman::session: the field probe is unbound");
    }
  }

  session::~session() = default;

  // The moved-from probe is unbound, so the source session is unbound too.
  session::session(session&&) noexcept             = default;
  session& session::operator= (session&&) noexcept = default;

  void session::check_bound() const {
    if (!m_probe) {
      throw std::logic_error("sand::tracker::kalman::session: the session is unbound (make it with "
                             "sand::tracker::kalman::engine::make_session())");
    }
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target,
                                                       const particle_hypothesis& hyp) {
    check_bound();
    return kalman::propagate(in, z_target, hyp, m_probe, m_propagator);
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                       const material_budget& material) {
    check_bound();
    return kalman::propagate(in, z_target, hyp, m_probe, material, m_propagator);
  }

  prediction session::wire_time(const state& s, const wire_geometry& w, int side) const {
    check_bound();
    return kalman::wire_time(s, w, side, m_calibration);
  }

  const reco_calibration& session::calibration() const {
    check_bound();
    return m_calibration;
  }

  const propagator_config& session::propagator_settings() const {
    check_bound();
    return m_propagator;
  }

} // namespace sand::tracker::kalman
