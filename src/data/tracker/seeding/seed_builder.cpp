#include "seed_builder.hpp"

#include <geoinfo/geoinfo.hpp>
#include <kalman/state.hpp>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace sand::tracker::seeding {

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seeding::seed_builder";

    /// The value at the dotted path of cfg (e.g. "points.max_chi2"); the groups on the way must be objects.
    const ufw::json& required(const ufw::json& cfg, std::string_view path) {
      const ufw::json* node = &cfg;
      std::size_t begin     = 0;
      while (true) {
        auto const dot = path.find('.', begin);
        if (!node->is_object()) {
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("{}: '{}' must be an object of keys, got {}.", s_name,
                                 begin == 0 ? "the configuration" : path.substr(0, begin - 1), node->dump()));
        }
        std::string const key(path.substr(begin, dot == std::string_view::npos ? dot : dot - begin));
        if (!node->contains(key)) {
          UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, path));
        }
        node = &node->at(key);
        if (dot == std::string_view::npos) {
          return *node;
        }
        begin = dot + 1;
      }
    }

    /// The number at path; its range is checked by triplets::check(const triplets::triplet_settings&).
    double number(const ufw::json& cfg, std::string_view path) {
      auto const& j = required(cfg, path);
      if (!j.is_number()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a number, got {}.", s_name, path, j.dump()));
      }
      return j.get<double>();
    }

    /// The integer at path, in [lower, INT_MAX]; the range of the setting is checked by triplets::check().
    int integer(const ufw::json& cfg, std::string_view path, int lower = std::numeric_limits<int>::min()) {
      auto const& j      = required(cfg, path);
      constexpr auto top = std::numeric_limits<int>::max();
      if (!j.is_number_integer() || j.get<long long>() < lower || j.get<long long>() > top) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be an integer in [{}, {}], got {}.", s_name, path, lower, top, j.dump()));
      }
      return j.get<int>();
    }

    /// The boolean at path.
    bool boolean(const ufw::json& cfg, std::string_view path) {
      auto const& j = required(cfg, path);
      if (!j.is_boolean()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be true or false, got {}.", s_name, path, j.dump()));
      }
      return j.get<bool>();
    }

    /// The settings of the seed building from the configuration of the builder: every key is required. The types are
    /// checked here, the ranges by triplets::check().
    triplets::triplet_settings read_settings(const ufw::json& cfg) {
      triplets::triplet_settings s;
      s.points.max_chi2        = number(cfg, "points.max_chi2");
      s.points.min_crossing    = number(cfg, "points.min_crossing");
      s.triplets.max_gap       = integer(cfg, "triplets.max_gap");
      s.triplets.max_slope     = number(cfg, "triplets.max_slope");
      s.triplets.max_line_chi2 = number(cfg, "triplets.max_line_chi2");
      s.bending_min_sin        = number(cfg, "bending_frame.min_sin");
      s.fit.max_iterations     = integer(cfg, "fit.max_iterations");
      s.fit.convergence        = number(cfg, "fit.convergence");
      s.fit.prior_position     = number(cfg, "fit.prior_position");
      s.fit.prior_slope        = number(cfg, "fit.prior_slope");
      s.fit.prior_qop          = number(cfg, "fit.prior_qop");
      auto const& offsets      = required(cfg, "fit.start_offsets");
      bool valid               = offsets.is_array();
      for (auto const& x : offsets) {
        valid = valid && x.is_number();
      }
      if (!valid) {
        UFW_EXCEPT(
            std::invalid_argument,
            fmt::format("{}: 'fit.start_offsets' must be an array of numbers [mm], got {}.", s_name, offsets.dump()));
      }
      s.fit.start_offsets  = offsets.get<std::vector<double>>();
      s.fit.ambiguity_chi2 = number(cfg, "fit.ambiguity_chi2");
      // Non-negative, so that the conversion keeps the value
      s.min_wires          = static_cast<std::size_t>(integer(cfg, "min_wires", 0));
      s.max_chi2_ndf       = number(cfg, "max_chi2_ndf");
      s.min_momentum       = number(cfg, "min_momentum");
      s.window_tolerance   = number(cfg, "window_tolerance");
      s.unique_points      = boolean(cfg, "unique_points");
      s.sigma_x            = number(cfg, "covariance.sigma_x");
      s.sigma_y            = number(cfg, "covariance.sigma_y");
      s.sigma_tx           = number(cfg, "covariance.sigma_tx");
      s.sigma_ty           = number(cfg, "covariance.sigma_ty");
      s.sigma_qop_relative = number(cfg, "covariance.sigma_qop_relative");
      s.sigma_qop_min      = number(cfg, "covariance.sigma_qop_min");
      if (auto const problem = triplets::check(s)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: {}", s_name, *problem));
      }
      return s;
    }

  } // namespace

  seed_builder::seed_builder(const ufw::config& cfg)
    : m_settings(read_settings(cfg)), m_geo(&ufw::context::current()->instance<sand::geoinfo>()) {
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
    r.seeds    = triplets::build_triplet_seeds(hits, keys, window, range, m_geo->tracker(), m_layout, probe, kfs,
                                               m_settings, r.counters);
    return r;
  }

} // namespace sand::tracker::seeding
