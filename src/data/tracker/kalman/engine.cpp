#include <kalman/engine.hpp>
#include <kalman/station_material.hpp>

#include <geoinfo/geoinfo.hpp>
#include <material/material_table.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <initializer_list>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sand::tracker::kalman {

  namespace {

    /// Throw if cfg is not an object or has a key that is not in allowed.
    void check_keys(const ufw::json& cfg, std::string_view where, std::initializer_list<std::string_view> allowed) {
      if (!cfg.is_object()) {
        UFW_ERROR("The {} configuration of sand::tracker::kalman::engine must be an object, got {}.", where,
                  cfg.dump());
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
          UFW_ERROR("Unknown key '{}' in the {} configuration of sand::tracker::kalman::engine.{}", item.key(), where,
                    hint);
        }
      }
    }

    /// The object `key` of cfg, which must be present.
    const ufw::json& required_object(const ufw::json& cfg, const char* key) {
      if (!cfg.contains(key)) {
        UFW_ERROR("sand::tracker::kalman::engine: missing required key '{}'.", key);
      }
      return cfg.at(key);
    }

    /// The number `where.key` of cfg, which must be present: the library has no default values.
    double required_number(const ufw::json& cfg, std::string_view where, const char* key) {
      if (!cfg.contains(key)) {
        UFW_ERROR("sand::tracker::kalman::engine: missing required key '{}.{}'.", where, key);
      }
      auto const& v = cfg.at(key);
      if (!v.is_number()) {
        UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be a number, got {}.", where, key, v.dump());
      }
      return v.get<double>();
    }

    /// The value `where.key` of cfg, which must be present.
    const ufw::json& required_value(const ufw::json& cfg, std::string_view where, const char* key) {
      if (!cfg.contains(key)) {
        UFW_ERROR("sand::tracker::kalman::engine: missing required key '{}.{}'.", where, key);
      }
      return cfg.at(key);
    }

    /// The array of numbers `where.key` of cfg, which must be present and not empty.
    std::vector<double> required_number_array(const ufw::json& cfg, std::string_view where, const char* key) {
      auto const& v = required_value(cfg, where, key);
      std::vector<double> out;
      bool valid = v.is_array() && !v.empty();
      for (auto const& x : v) {
        valid = valid && x.is_number();
        if (valid) {
          out.push_back(x.get<double>());
        }
      }
      if (!valid) {
        UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be a non-empty array of numbers, got {}.", where, key,
                  v.dump());
      }
      return out;
    }

    /// The non-negative integer `where.key` of cfg, which must be present.
    int required_count(const ufw::json& cfg, std::string_view where, const char* key) {
      auto const& v = required_value(cfg, where, key);
      if (!v.is_number_integer() || v.get<long long>() < 0) {
        UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be a non-negative integer, got {}.", where, key,
                  v.dump());
      }
      return v.get<int>();
    }

    /// The boolean `where.key` of cfg, which must be present.
    bool required_bool(const ufw::json& cfg, std::string_view where, const char* key) {
      auto const& v = required_value(cfg, where, key);
      if (!v.is_boolean()) {
        UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be true or false, got {}.", where, key, v.dump());
      }
      return v.get<bool>();
    }

    /// The initial weights of the DAF, `where.key` of cfg: "equal" or "prediction".
    daf_initial_weights required_initial_weights(const ufw::json& cfg, std::string_view where, const char* key) {
      auto const& v = required_value(cfg, where, key);
      if (v == "equal") {
        return daf_initial_weights::equal;
      }
      if (v == "prediction") {
        return daf_initial_weights::prediction;
      }
      UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be \"equal\" or \"prediction\", got {}.", where, key,
                v.dump());
    }

    /// As required_number(), and the value must be positive.
    double required_positive(const ufw::json& cfg, std::string_view where, const char* key) {
      double const v = required_number(cfg, where, key);
      if (!(v > 0.)) {
        UFW_ERROR("sand::tracker::kalman::engine: '{}.{}' must be positive, got {}.", where, key, v);
      }
      return v;
    }

    /// What the "material_model" configuration gives: the material and the thickness of the track of the
    /// propagations outside a fit, both absent for no material.
    struct material_choice {
      std::unique_ptr<const sand::material_budget> budget;
      std::optional<scattering_context> propagation;
    };

    /**
     * The material budget of the "material_model" configuration, built from the global data of the current context,
     * and the thickness of the track of the propagations outside a fit; neither for no material. One branch per type,
     * which checks the keys of that type: a new type is one more branch here.
     */
    material_choice make_material(const ufw::json& cfg) {
      if (!cfg.is_object()) {
        UFW_ERROR("The material_model configuration of sand::tracker::kalman::engine must be an object, got {}.",
                  cfg.dump());
      }
      auto const& type = required_value(cfg, "material_model", "type");
      if (type == "none") {
        // No material, no scattering: a thickness of the track would have no use
        check_keys(cfg, "material_model", {"type"});
        return {};
      }
      if (type == "stations") {
        check_keys(cfg, "material_model", {"type", "propagation_track_thickness"});
        // Positive: a configured zero would silently give back the formula per layer. JSON has no NaN or infinity.
        scattering_context const propagation{required_positive(cfg, "material_model", "propagation_track_thickness")};
        auto& ctx = *ufw::context::current();
        return {std::make_unique<station_material_budget>(ctx.instance<sand::geoinfo>().tracker(),
                                                          ctx.instance<sand::material_table>()),
                propagation};
      }
      UFW_ERROR("sand::tracker::kalman::engine: 'material_model.type' must be \"stations\" or \"none\", got {}.",
                type.dump());
    }

  } // namespace

  engine::engine(const ufw::config& cfg) : m_field(nullptr) {
    check_keys(cfg, "top level", {"calibration", "propagator", "daf", "material_model"});

    // Every tunable parameter is required: neither the engine nor the structs have default values.
    auto const& c = required_object(cfg, "calibration");
    check_keys(c, "calibration", {"drift_velocity", "wire_velocity", "time_resolution", "t0_offset"});
    m_calibration = reco_calibration{
        required_positive(c, "calibration", "drift_velocity"), required_positive(c, "calibration", "wire_velocity"),
        required_positive(c, "calibration", "time_resolution"), required_number(c, "calibration", "t0_offset")};

    auto const& p = required_object(cfg, "propagator");
    check_keys(p, "propagator", {"max_step", "max_slope"});
    m_propagator = propagator_config{required_positive(p, "propagator", "max_step"),
                                     required_positive(p, "propagator", "max_slope")};

    auto const& d = required_object(cfg, "daf");
    check_keys(d, "daf",
               {"temperatures", "chi2_cut", "max_iterations", "convergence_threshold", "min_weight", "anneal_variance",
                "initial_weights", "final_prior_scale"});
    m_daf = daf_config{required_number_array(d, "daf", "temperatures"),
                       required_positive(d, "daf", "chi2_cut"),
                       required_count(d, "daf", "max_iterations"),
                       required_positive(d, "daf", "convergence_threshold"),
                       required_number(d, "daf", "min_weight"),
                       required_bool(d, "daf", "anneal_variance"),
                       required_initial_weights(d, "daf", "initial_weights"),
                       required_positive(d, "daf", "final_prior_scale")};
    if (auto const problem = check(m_daf)) {
      UFW_ERROR("sand::tracker::kalman::engine: invalid 'daf' configuration: {}.", *problem);
    }

    auto const& material_model = required_object(cfg, "material_model");

    // The field of the job is the one of sand::geoinfo (field in tesla, see state.hpp)
    auto const& gi = ufw::context::current()->instance<sand::geoinfo>();
    if (!gi.has_field()) {
      UFW_ERROR("sand::tracker::kalman::engine: sand::geoinfo has no magnetic field. Configure the \"field_model\" "
                "key of sand::geoinfo, e.g. \"field_model\" : {}.",
                R"({ "type" : "uniform", "value" : [0.6, 0.0, 0.0] })");
    }
    m_field = &gi.field();

    // After the field: the material of the stations needs sand::geoinfo too
    auto material            = make_material(material_model);
    m_material               = std::move(material.budget);
    m_propagation_scattering = material.propagation;

    UFW_INFO("sand::tracker::kalman::engine: field of sand::geoinfo: {}; material: {}; drift velocity {} mm/ns, wire "
             "velocity {} mm/ns, time resolution {} ns, t0 offset {} ns, max step {} mm, max slope {}.",
             m_field->description(), m_material ? m_material->description() : "none", m_calibration.drift_velocity,
             m_calibration.wire_velocity, m_calibration.time_resolution, m_calibration.t0_offset, m_propagator.max_step,
             m_propagator.max_slope);
    if (m_propagation_scattering) {
      UFW_INFO("sand::tracker::kalman::engine: multiple scattering with the logarithm of the Highland formula on the "
               "thickness of the track: computed by each fit; {} X0 in the propagations outside a fit.",
               m_propagation_scattering->track_thickness);
    }
    std::string schedule;
    for (double t : m_daf.temperatures) {
      schedule += (schedule.empty() ? "" : ", ") + fmt::format("{}", t);
    }
    UFW_INFO(
        "sand::tracker::kalman::engine: DAF with temperatures [{}], chi2 cut {}, at most {} extra passes, "
        "convergence threshold {}, minimum weight {}, variance annealing {}, {} initial weights, final prior scale "
        "{}.",
        schedule, m_daf.chi2_cut, m_daf.max_iterations, m_daf.convergence_threshold, m_daf.min_weight,
        m_daf.anneal_variance ? "on" : "off",
        m_daf.initial_weights == daf_initial_weights::prediction ? "prediction" : "equal", m_daf.final_prior_scale);
  }

  engine::~engine() = default;

  session engine::make_session() const {
    if (m_material) {
      return session(sand::field_probe(*m_field), sand::material_probe(*m_material), *m_propagation_scattering,
                     m_propagator, m_calibration, m_daf);
    }
    return session(sand::field_probe(*m_field), m_propagator, m_calibration, m_daf);
  }

} // namespace sand::tracker::kalman
