#include <tracker_kalman/tracker_kalman.hpp>

#include <geoinfo/geoinfo.hpp>
#include <tracker_material/tracker_material.hpp>

#include <common/utils/settings_checks.h>
#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <string_view>

namespace sand::tracker {

  namespace {

    constexpr std::string_view s_name = "sand::tracker::tracker_kalman";

    double read_max_step(const ufw::json& cfg) {
      namespace su = sand::utils;
      su::known_keys(cfg, s_name, {"max_step"});
      double const max_step = su::number(cfg, s_name, "max_step");
      su::check(s_name, su::number("max_step", max_step, 0., false));
      return max_step;
    }

    /// The step is read first, so that an error of the configuration does not depend on the other globals
    kalman::propagation_setup make_propagation(const ufw::json& cfg) {
      double const max_step = read_max_step(cfg);
      auto& context         = *ufw::context::current();
      return {context.instance<geoinfo>().field(), context.instance<tracker_material>().model(), max_step};
    }

  } // namespace

  tracker_kalman::tracker_kalman(const ufw::config& cfg)
    : m_propagation(make_propagation(cfg)), m_calibration(ufw::context::current()->instance<tracker_calibration>()) {
    UFW_INFO("{}: field {}, largest step {} mm.", s_name, m_propagation.field.description(), m_propagation.max_step);
  }

  std::optional<kalman::propagation> tracker_kalman::propagate_to_plane(const state& from, double z,
                                                                        const particle& particle,
                                                                        double radiation_lengths) const {
    return kalman::propagate_to_plane(from, z, particle, radiation_lengths, m_propagation);
  }

  kalman::expected_measurement tracker_kalman::expected_tdc(const state& at_wire,
                                                            const geoinfo::tracker_info::wire& wire, int side) const {
    return kalman::expected_tdc(at_wire, wire, side, m_calibration.at(wire));
  }

} // namespace sand::tracker
