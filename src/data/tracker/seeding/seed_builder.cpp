#include "seed_builder.hpp"
#include "triplet_seeding.hpp"

#include <geoinfo/geoinfo.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_kalman/tracker_kalman.hpp>
#include <tracker/state.h>

#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>

namespace sand::tracker::seeding {

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::seeding::seed_builder";

    /// The settings of the seed building from the configuration of the builder: every key is required. The types are
    /// checked as the keys are read (common/utils/settings_reader.h), the ranges by triplets::check().
    triplets::triplet_settings read_settings(const ufw::json& cfg) {
      triplets::triplet_settings s;
      s.points.max_chi2        = su::number(cfg, s_name, "points.max_chi2");
      s.points.min_crossing    = su::number(cfg, s_name, "points.min_crossing");
      s.max_gap                = su::integer<int>(cfg, s_name, "triplets.max_gap");
      s.max_slope              = su::number(cfg, s_name, "triplets.max_slope");
      s.max_line_chi2          = su::number(cfg, s_name, "triplets.max_line_chi2");
      s.bending_min_sin        = su::number(cfg, s_name, "bending_frame.min_sin");
      s.fit.max_iterations     = su::integer<int>(cfg, s_name, "fit.max_iterations");
      s.fit.convergence        = su::number(cfg, s_name, "fit.convergence");
      s.fit.prior_position     = su::number(cfg, s_name, "fit.prior_position");
      s.fit.prior_slope        = su::number(cfg, s_name, "fit.prior_slope");
      s.fit.prior_qop          = su::number(cfg, s_name, "fit.prior_qop");
      s.fit.start_offsets      = su::numbers(cfg, s_name, "fit.start_offsets");
      s.fit.ambiguity_chi2     = su::number(cfg, s_name, "fit.ambiguity_chi2");
      s.min_wires              = su::integer<std::size_t>(cfg, s_name, "min_wires");
      s.max_chi2_ndf           = su::number(cfg, s_name, "max_chi2_ndf");
      s.min_momentum           = su::number(cfg, s_name, "min_momentum");
      s.window_tolerance       = su::number(cfg, s_name, "window_tolerance");
      s.unique_points          = su::boolean(cfg, s_name, "unique_points");
      s.sigma_x                = su::number(cfg, s_name, "covariance.sigma_x");
      s.sigma_y                = su::number(cfg, s_name, "covariance.sigma_y");
      s.sigma_tx               = su::number(cfg, s_name, "covariance.sigma_tx");
      s.sigma_ty               = su::number(cfg, s_name, "covariance.sigma_ty");
      s.sigma_qop_relative     = su::number(cfg, s_name, "covariance.sigma_qop_relative");
      s.sigma_qop_min          = su::number(cfg, s_name, "covariance.sigma_qop_min");
      su::check(s_name, triplets::check(s));
      return s;
    }

  } // namespace

  seed_builder::seed_builder(const ufw::config& cfg)
    : m_settings(std::make_unique<const triplets::triplet_settings>(read_settings(cfg))),
      m_geo(ufw::context::current()->instance<sand::geoinfo>()),
      m_calibration(ufw::context::current()->instance<tracker_calibration>()),
      m_propagation(ufw::context::current()->instance<tracker_kalman>().propagation()) {
    UFW_INFO("{}: {} stations; field of sand::geoinfo: {}.", s_name, m_geo.tracker().stations().size(),
             m_propagation.field.description());
  }

  seed_builder::~seed_builder() = default;

  build_result seed_builder::build(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                   std::size_t window, const reco::timerange& range) const {
    std::vector<kalman::located_hit> located;
    located.reserve(keys.size());
    for (auto const& key : keys) {
      located.push_back(kalman::make_located_hit(key, hits, m_geo.tracker(), m_calibration));
    }
    build_result r;
    r.seeds = triplets::build_triplet_seeds(hits, located, window, range, m_propagation.field, m_propagation.max_step,
                                            *m_settings, r.quality_failed);
    return r;
  }

} // namespace sand::tracker::seeding
