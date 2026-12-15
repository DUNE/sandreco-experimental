#include "seed_builder.hpp"

#include <geoinfo/geoinfo.hpp>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <string_view>

namespace sand::tracker::seeding {

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seeding::seed_builder";

  } // namespace

  seed_builder::seed_builder(const ufw::config& cfg)
    : m_settings(parse_settings(cfg, s_name)), m_geo(&ufw::context::current()->instance<sand::geoinfo>()) {
    // The bending plane of each triplet is orthogonal to the field
    if (!m_geo->has_field()) {
      UFW_ERROR("{}: sand::geoinfo has no magnetic field. Configure the \"field_model\" key of sand::geoinfo, e.g. "
                "\"field_model\" : {}.",
                s_name, R"({ "type" : "uniform", "value" : [0.6, 0.0, 0.0] })");
    }
    m_layout = station_layout(m_geo->tracker());
    UFW_INFO("{}: {} stations; field of sand::geoinfo: {}.", s_name, m_layout.stations(), m_geo->field().description());
  }

  build_result seed_builder::build(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                   std::size_t window, const reco::timerange& range,
                                   sand::tracker::kalman::session& kfs) const {
    build_result r;
    // A probe for this call only: the builder keeps no lookup state
    auto probe = m_geo->make_field_probe();
    r.seeds    = build_seeds(hits, keys, window, range, m_geo->tracker(), m_layout, probe, kfs, m_settings, r.counters);
    return r;
  }

} // namespace sand::tracker::seeding
