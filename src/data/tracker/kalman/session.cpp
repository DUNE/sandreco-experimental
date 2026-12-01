#include <kalman/session.hpp>

#include <stdexcept>
#include <utility>

namespace sand::tracker::kalman {

  // Unbound: the probe is unbound and the settings are zero (no temperatures for the DAF), which propagate() and
  // daf_fit() would reject anyway.
  session::session() : m_propagator{}, m_calibration{}, m_daf{} {}

  session::session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal,
                   const daf_config& daf)
    : m_probe(std::move(probe)), m_propagator(prop), m_calibration(cal), m_daf(daf) {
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

  daf_outcome session::fit(track& trk, const state& seed, const material_budget& material) {
    check_bound();
    return daf_fit(trk, seed, m_probe, material, m_calibration, m_propagator, m_daf);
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

  const daf_config& session::daf_settings() const {
    check_bound();
    return m_daf;
  }

} // namespace sand::tracker::kalman
