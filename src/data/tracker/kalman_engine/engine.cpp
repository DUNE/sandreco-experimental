#include <kalman_engine/engine.hpp>

#include <common/utils/settings_checks.h>
#include <common/utils/settings_reader.h>

#include <ufw/config.hpp>

#include <fmt/format.h>

#include <string_view>

namespace sand::tracker::kalman {

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::kalman::engine";

    /// The settings of the annealing filter: every key is required
    daf_config read_daf(const ufw::json& cfg) {
      su::known_keys(su::required(cfg, s_name, "daf"), "sand::tracker::kalman::engine, block 'daf'",
                     {"temperatures", "chi2_cut", "max_iterations", "convergence_threshold", "min_weight",
                      "anneal_variance", "initial_weights", "final_prior_scale"});
      daf_config daf;
      daf.temperatures          = su::numbers(cfg, s_name, "daf.temperatures");
      daf.chi2_cut              = su::number(cfg, s_name, "daf.chi2_cut");
      daf.max_iterations        = su::integer<int>(cfg, s_name, "daf.max_iterations");
      daf.convergence_threshold = su::number(cfg, s_name, "daf.convergence_threshold");
      daf.min_weight            = su::number(cfg, s_name, "daf.min_weight");
      daf.anneal_variance       = su::boolean(cfg, s_name, "daf.anneal_variance");
      daf.initial_weights       = su::choice<daf_initial_weights>(
          cfg, s_name, "daf.initial_weights",
          {{"equal", daf_initial_weights::equal}, {"prediction", daf_initial_weights::prediction}});
      daf.final_prior_scale = su::number(cfg, s_name, "daf.final_prior_scale");
      su::check(s_name, check(daf));
      return daf;
    }

  } // namespace

  engine::engine(const ufw::config& cfg) {
    su::known_keys(cfg, s_name, {"max_step", "daf"});
    m_max_step = su::number(cfg, s_name, "max_step");
    su::check(s_name, su::number("max_step", m_max_step, 0., false));
    m_daf = read_daf(cfg);

    UFW_INFO("{}: max step {} mm.", s_name, m_max_step);
    UFW_INFO("{}: DAF with temperatures [{}], chi2 cut {}, at most {} extra passes, convergence threshold {}, minimum "
             "weight {}, variance annealing {}, {} initial weights, final prior scale {}.",
             s_name, fmt::join(m_daf.temperatures, ", "), m_daf.chi2_cut, m_daf.max_iterations,
             m_daf.convergence_threshold, m_daf.min_weight, m_daf.anneal_variance ? "on" : "off",
             m_daf.initial_weights == daf_initial_weights::prediction ? "prediction" : "equal",
             m_daf.final_prior_scale);
  }

} // namespace sand::tracker::kalman
