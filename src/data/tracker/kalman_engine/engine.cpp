#include <kalman_engine/engine.hpp>
#include <kalman_engine/station_material.hpp>

#include <geoinfo/geoinfo.hpp>
#include <material/material_table.hpp>

#include <common/utils/settings_reader.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <fmt/format.h>

#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace sand::tracker::kalman {

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::kalman::engine";

    /// Throw if cfg is not an object or has a key that is not in allowed.
    void check_keys(const ufw::json& cfg, std::string_view where, std::initializer_list<std::string_view> allowed) {
      if (!cfg.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("The {} configuration of {} must be an object, got {}.", where, s_name, cfg.dump()));
      }
      for (auto const& item : cfg.items()) {
        bool known = false;
        for (auto const& a : allowed) {
          known = known || item.key() == a;
        }
        if (!known) {
          // The engine had a "field" key before the field moved to sand::geoinfo: say where it goes now
          char const* const hint = item.key() == "field" ? " The field is configured by the \"field_model\" key of "
                                                           "sand::geoinfo."
                                                         : "";
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("Unknown key '{}' in the {} configuration of {}.{}", item.key(), where, s_name, hint));
        }
      }
    }

    /// The material models of the key material_model.type
    enum class material_kind { stations, none };

  } // namespace

  engine::engine(const ufw::config& cfg) : m_field(nullptr) {
    // Unknown keys are rejected at every level, so that a misspelt key is not silently ignored
    check_keys(cfg, "top level", {"calibration", "propagator", "daf", "material_model"});
    check_keys(su::required(cfg, s_name, "calibration"), "calibration",
               {"drift_velocity", "wire_velocity", "time_resolution", "t0_offset"});
    check_keys(su::required(cfg, s_name, "propagator"), "propagator", {"max_step", "max_slope"});
    check_keys(su::required(cfg, s_name, "daf"), "daf",
               {"temperatures", "chi2_cut", "max_iterations", "convergence_threshold", "min_weight", "anneal_variance",
                "initial_weights", "final_prior_scale"});
    // Every material model has the key type only
    check_keys(su::required(cfg, s_name, "material_model"), "material_model", {"type"});

    // Every tunable parameter is required: neither the engine nor the structs have default values. The types are
    // checked as the keys are read (common/utils/settings_reader.h), the ranges by the checks of the structs
    m_calibration.drift.velocity  = su::number(cfg, s_name, "calibration.drift_velocity");
    m_calibration.wire_velocity   = su::number(cfg, s_name, "calibration.wire_velocity");
    m_calibration.time_resolution = su::number(cfg, s_name, "calibration.time_resolution");
    m_calibration.t0_offset       = su::number(cfg, s_name, "calibration.t0_offset");
    m_propagator.max_step         = su::number(cfg, s_name, "propagator.max_step");
    m_propagator.max_slope        = su::number(cfg, s_name, "propagator.max_slope");
    m_daf.temperatures            = su::numbers(cfg, s_name, "daf.temperatures");
    m_daf.chi2_cut                = su::number(cfg, s_name, "daf.chi2_cut");
    m_daf.max_iterations          = su::integer<int>(cfg, s_name, "daf.max_iterations");
    m_daf.convergence_threshold   = su::number(cfg, s_name, "daf.convergence_threshold");
    m_daf.min_weight              = su::number(cfg, s_name, "daf.min_weight");
    m_daf.anneal_variance         = su::boolean(cfg, s_name, "daf.anneal_variance");
    m_daf.initial_weights         = su::choice<daf_initial_weights>(
        cfg, s_name, "daf.initial_weights",
        {{"equal", daf_initial_weights::equal}, {"prediction", daf_initial_weights::prediction}});
    m_daf.final_prior_scale = su::number(cfg, s_name, "daf.final_prior_scale");
    auto const material     = su::choice<material_kind>(
        cfg, s_name, "material_model.type", {{"stations", material_kind::stations}, {"none", material_kind::none}});
    su::check(s_name, su::first({check(m_calibration), check(m_propagator), check(m_daf)}));

    // The field of the job is the one of sand::geoinfo (field in tesla, see state.hpp)
    auto& ctx      = *ufw::context::current();
    auto const& gi = ctx.instance<sand::geoinfo>();
    if (!gi.has_field()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: sand::geoinfo has no magnetic field. Configure the \"field_model\" key of "
                             "sand::geoinfo, e.g. \"field_model\" : {}.",
                             s_name, R"({ "type" : "uniform", "value" : [0.6, 0.0, 0.0] })"));
    }
    m_field = &gi.field();

    // After the field: the material of the stations needs sand::geoinfo too. nullptr: no material
    if (material == material_kind::stations) {
      m_material = std::make_unique<station_material_budget>(gi.tracker(), ctx.instance<sand::material_table>());
    }

    UFW_INFO("{}: field of sand::geoinfo: {}; material: {}; drift velocity {} mm/ns, wire velocity {} mm/ns, time "
             "resolution {} ns, t0 offset {} ns, max step {} mm, max slope {}.",
             s_name, m_field->description(), m_material ? m_material->description() : "none",
             m_calibration.drift.velocity, m_calibration.wire_velocity, m_calibration.time_resolution,
             m_calibration.t0_offset, m_propagator.max_step, m_propagator.max_slope);
    UFW_INFO("{}: DAF with temperatures [{}], chi2 cut {}, at most {} extra passes, convergence threshold {}, minimum "
             "weight {}, variance annealing {}, {} initial weights, final prior scale {}.",
             s_name, fmt::join(m_daf.temperatures, ", "), m_daf.chi2_cut, m_daf.max_iterations,
             m_daf.convergence_threshold, m_daf.min_weight, m_daf.anneal_variance ? "on" : "off",
             m_daf.initial_weights == daf_initial_weights::prediction ? "prediction" : "equal",
             m_daf.final_prior_scale);
  }

  engine::~engine() = default;

  session engine::make_session() const {
    if (m_material) {
      return session(sand::field_probe(*m_field), sand::material_probe(*m_material), m_propagator, m_calibration,
                     m_daf);
    }
    return session(sand::field_probe(*m_field), m_propagator, m_calibration, m_daf);
  }

} // namespace sand::tracker::kalman
