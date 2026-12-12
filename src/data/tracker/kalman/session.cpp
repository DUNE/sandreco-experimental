#include <kalman/session.hpp>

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
      return material.radiation_lengths(sand::pos_3d(in.par[X], in.par[Y], in.z), in.par[TX], in.par[TY], in.direction,
                                        z_target);
    }
  } // namespace

  // Unbound: the probe is unbound and the settings are zero (no temperatures for the DAF), which propagate() and
  // daf_fit() would reject anyway.
  session::session() : m_propagator{}, m_calibration{}, m_daf{} {}

  session::session(sand::field_probe probe, const propagator_config& prop, const reco_calibration& cal,
                   const daf_config& daf)
    : m_probe(std::move(probe)), m_propagator(prop), m_calibration(cal), m_daf(daf) {
    if (!m_probe) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::session: the field probe is unbound");
    }
  }

  session::session(sand::field_probe probe, sand::material_probe material, const propagator_config& prop,
                   const reco_calibration& cal, const daf_config& daf)
    : session(std::move(probe), prop, cal, daf) {
    if (!material) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::session: the material probe is unbound (for a session "
                                        "without material use the constructor without it)");
    }
    m_material = std::move(material);
  }

  session::~session() = default;

  // The moved-from probes are unbound, so the source session is unbound and has no material.
  session::session(session&&) noexcept             = default;
  session& session::operator= (session&&) noexcept = default;

  void session::check_bound() const {
    if (!m_probe) {
      UFW_EXCEPT(std::logic_error, "sand::tracker::kalman::session: the session is unbound (make it with "
                                   "sand::tracker::kalman::engine::make_session())");
    }
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target,
                                                       const particle_hypothesis& hyp) {
    check_bound();
    if (m_material) {
      double const t = propagation_radiation_lengths(m_material, in, z_target);
      return kalman::propagate(in, z_target, hyp, m_probe, m_material, t, m_propagator);
    }
    return kalman::propagate(in, z_target, hyp, m_probe, m_propagator);
  }

  std::optional<propagation_result> session::propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                                       sand::material_probe& material) {
    check_bound();
    double const t = propagation_radiation_lengths(material, in, z_target);
    return kalman::propagate(in, z_target, hyp, m_probe, material, t, m_propagator);
  }

  std::optional<propagation_result> session::propagate_in_field(const state& in, double z_target,
                                                                const particle_hypothesis& hyp) {
    check_bound();
    return kalman::propagate(in, z_target, hyp, m_probe, m_propagator);
  }

  daf_outcome session::fit(track& trk, const state& seed, fit_direction dir) {
    check_bound();
    if (m_material) {
      return daf_fit(trk, seed, m_probe, m_material, m_calibration, m_propagator, m_daf, dir);
    }
    sand::material_probe none(no_material());
    return daf_fit(trk, seed, m_probe, none, m_calibration, m_propagator, m_daf, dir);
  }

  daf_outcome session::fit(track& trk, const state& seed, sand::material_probe& material, fit_direction dir) {
    check_bound();
    return daf_fit(trk, seed, m_probe, material, m_calibration, m_propagator, m_daf, dir);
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
