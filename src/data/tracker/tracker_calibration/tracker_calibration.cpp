#include <tracker_calibration/tracker_calibration.hpp>

#include <geoinfo/geoinfo.hpp>

#include <common/utils/settings_checks.h>
#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <limits>
#include <string_view>

namespace sand::tracker {

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::tracker_calibration";

    /// The constants of the configuration, checked
    wire_calibration read_constants(const ufw::json& cfg) {
      su::known_keys(cfg, s_name, {"drift_velocity", "wire_velocity", "time_resolution", "t0"});
      wire_calibration const c{su::number(cfg, s_name, "drift_velocity"), su::number(cfg, s_name, "wire_velocity"),
                               su::number(cfg, s_name, "time_resolution"), su::number(cfg, s_name, "t0")};
      su::check(s_name, su::first({su::number("drift_velocity", c.drift_velocity, 0., false),
                                   su::number("wire_velocity", c.wire_velocity, 0., false),
                                   su::number("time_resolution", c.time_resolution, 0., false),
                                   su::number("t0", c.t0, -std::numeric_limits<double>::infinity(), false)}));
      return c;
    }

  } // namespace

  tracker_calibration::tracker_calibration(const ufw::config& cfg)
    : m_tracker(ufw::context::current()->instance<geoinfo>().tracker()),
      m_wires(m_tracker.wire_count(), read_constants(cfg)) {
    auto const& c = m_wires.front();
    UFW_INFO("{}: {} wires with drift velocity {} mm/ns, wire velocity {} mm/ns, time resolution {} ns, t0 {} ns.",
             s_name, m_wires.size(), c.drift_velocity, c.wire_velocity, c.time_resolution, c.t0);
  }

  const wire_calibration& tracker_calibration::at(const geoinfo::tracker_info::wire& wire) const {
    return m_wires[m_tracker.place(wire).wire_index];
  }

} // namespace sand::tracker
