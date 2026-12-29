#include "seed_finder.hpp"

#include "space_points.hpp"

#include <common/utils/settings_checks.h>
#include <common/utils/settings_reader.h>
#include <geoinfo/geoinfo.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <particle_table/particle_table.hpp>
#include <tracker/wire_hit.h>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_kalman/tracker_kalman.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed_finder
   *
   * \brief Finds the seeds of the tracks in each slice of the spill: a state with its covariance, and its hits.
   *
   * In each slice:
   * 1. in every station, the groups of adjacent wires of the three views that cross in a point (space_points.hpp);
   * 2. three points in nearby stations on a straight line, except where the field bends it (point_triplets.hpp);
   * 3. from the line, the time and the momentum that agree with the signals, trying both sides of every wire
   *    (time_fit.hpp);
   * 4. a fit with a bad chi2, or with a time outside the slice, is discarded; the others are the seeds, ordered from
   *    the smallest chi2 / ndf.
   *
   * Every seed is propagated as a pion. Seeds can share hits, and a particle can have many: choosing is the work of
   * sand::tracker::track_finder. See docs/tracker/pattern_recognition.md, section "Seeds".
   *
   * \subsection Configuration
   * Every key is required, and an unknown key is an error.
   *
   * | Name             | Type     | Unit     | Range | Description                                                    |
   * |------------------|----------|----------|-------|----------------------------------------------------------------|
   * | `time_tolerance` | `double` | ns       | >= 0  | Error allowed on the times: of a point, of a seed in its slice |
   * | `max_point_chi2` | `double` |          | > 0   | Largest chi2 of the crossing of three views                    |
   * | `max_gap`        | `int`    | stations | >= 0  | Stations that can be skipped in a seed                         |
   * | `max_slope`      | `double` |          | > 0   | Largest slope across the field                                 |
   * | `max_line_chi2`  | `double` |          | > 0   | Largest chi2 of the line along the field                       |
   * | `prior_qop`      | `double` | 1/MeV    | > 0   | Error on q/p = 0 at the start                                  |
   * | `ambiguity_chi2` | `double` |          | >= 0  | Two solutions closer than this are ambiguous                   |
   * | `min_momentum`   | `double` | MeV      | > 0   | Least momentum of a seed                                       |
   * | `max_chi2_ndf`   | `double` |          | > 0   | Largest chi2 / ndf of a seed                                   |
   *
   * Reference values:
   *
   * | Name             | Reference | Justification                                       |
   * |------------------|-----------|-----------------------------------------------------|
   * | `time_tolerance` | 10.0      | 3 sigma of the time resolution, as the slices       |
   * | `max_point_chi2` | 9.0       | 3 sigma, 1 degree of freedom                        |
   * | `max_gap`        | 1         | Hand-chosen, issue 189                              |
   * | `max_slope`      | 2.0       | Hand-chosen: 63 degrees                             |
   * | `max_line_chi2`  | 9.0       | 3 sigma, 1 degree of freedom                        |
   * | `prior_qop`      | 0.01      | Hand-chosen: 100 MeV                                |
   * | `ambiguity_chi2` | 4.0       | 2 sigma on one parameter, the time                  |
   * | `min_momentum`   | 20.0      | Hand-chosen                                         |
   * | `max_chi2_ndf`   | 5.0       | 3 sigma with 3 degrees of freedom                   |
   *
   * \subsection Dependencies
   * | Type                                 | Comment                                 |
   * |--------------------------------------|-----------------------------------------|
   * | `sand::geoinfo`                      | The wires and the field                 |
   * | `sand::tracker::tracker_calibration` | The constants of the wires              |
   * | `sand::tracker::tracker_kalman`      | The propagation and the expected TDCs   |
   * | `sand::particle_table`               | The pion                                |
   *
   * \subsection Requirements
   * | Name     | Type                          | Comment                                                  |
   * |----------|-------------------------------|----------------------------------------------------------|
   * | `hits`   | `sand::tracker::tracker_hits` | `tracker_hits_store`, from sand::tracker::hit_builder    |
   * | `slices` | `sand::tracker::spill_slices` | The slices of the hits, from sand::tracker::spill_slicer |
   *
   * \subsection Products
   * | Name    | Type                   | Comment                                       |
   * |---------|------------------------|-----------------------------------------------|
   * | `seeds` | `sand::tracker::seeds` | By slice, then from the smallest chi2 / ndf   |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::seed_finder" : { "time_tolerance" : 10.0, "max_point_chi2" : 9.0, "max_gap" : 1,
   *     "max_slope" : 2.0, "max_line_chi2" : 9.0, "prior_qop" : 0.01, "ambiguity_chi2" : 4.0, "min_momentum" : 20.0,
   *     "max_chi2_ndf" : 5.0 },
   *   "reqs" : { "hits" : "tracker_hits_store", "slices" : "tracker_slices" },
   *   "prods" : { "seeds" : "tracker_seeds" }
   * }
   * \endcode
   */
  seed_finder::seed_finder()
    : process({{"hits", "sand::tracker::tracker_hits"}, {"slices", "sand::tracker::spill_slices"}},
              {{"seeds", "sand::tracker::seeds"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seed_finder";

    constexpr int s_pion = 211; // PDG code of the particle of the propagations

    std::vector<const kalman::located_hit*> hits_of(const point_triplet& triplet) {
      std::vector<const kalman::located_hit*> hits;
      for (auto const* point : triplet.points) {
        hits.insert(hits.end(), point->first_hits.begin(), point->first_hits.end());
      }
      return hits;
    }

    seed make_seed(const time_fit& fit, const std::vector<const kalman::located_hit*>& fitted_hits,
                   const tracker_hits& hits, std::size_t slice_index) {
      seed result;
      result.state = fit.state;
      result.slice = slice_index;
      result.chi2  = fit.chi2;
      result.ndf   = fit.ndf;
      for (auto const* hit : fitted_hits) {
        result.hits.push_back(hits.key(hit->hit));
      }
      std::sort(result.hits.begin(), result.hits.end(),
                [](const tracker_hits_index& a, const tracker_hits_index& b) { return a.get() < b.get(); });
      return result;
    }

  } // namespace

  seed_finder::settings seed_finder::read_settings(const ufw::config& cfg) {
    namespace su = sand::utils;
    su::known_keys(cfg, s_name,
                   {"time_tolerance", "max_point_chi2", "max_gap", "max_slope", "max_line_chi2", "prior_qop",
                    "ambiguity_chi2", "min_momentum", "max_chi2_ndf"});
    settings s{};
    s.triplets.time_tolerance = su::number(cfg, s_name, "time_tolerance");
    s.max_point_chi2          = su::number(cfg, s_name, "max_point_chi2");
    s.triplets.max_gap        = su::integer<int>(cfg, s_name, "max_gap");
    s.triplets.max_slope      = su::number(cfg, s_name, "max_slope");
    s.triplets.max_line_chi2  = su::number(cfg, s_name, "max_line_chi2");
    s.time_fit.prior_qop      = su::number(cfg, s_name, "prior_qop");
    s.time_fit.ambiguity_chi2 = su::number(cfg, s_name, "ambiguity_chi2");
    s.time_fit.min_momentum   = su::number(cfg, s_name, "min_momentum");
    s.max_chi2_ndf            = su::number(cfg, s_name, "max_chi2_ndf");
    su::check(s_name, su::first({su::number("time_tolerance", s.triplets.time_tolerance, 0., true),
                                 su::number("max_point_chi2", s.max_point_chi2, 0., false),
                                 su::integer("max_gap", s.triplets.max_gap, 0),
                                 su::number("max_slope", s.triplets.max_slope, 0., false),
                                 su::number("max_line_chi2", s.triplets.max_line_chi2, 0., false),
                                 su::number("prior_qop", s.time_fit.prior_qop, 0., false),
                                 su::number("ambiguity_chi2", s.time_fit.ambiguity_chi2, 0., true),
                                 su::number("min_momentum", s.time_fit.min_momentum, 0., false),
                                 su::number("max_chi2_ndf", s.max_chi2_ndf, 0., false)}));
    return s;
  }

  void seed_finder::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_settings = read_settings(cfg);
  }

  bool seed_finder::is_good(const time_fit& fit, const reco::timerange& interval) const {
    double const tolerance = m_settings.triplets.time_tolerance;
    double const time      = fit.state.t();
    return fit.chi2 <= m_settings.max_chi2_ndf * fit.ndf && time >= interval.earliest() - tolerance
        && time <= interval.latest() + tolerance;
  }

  std::vector<seed> seed_finder::find_seeds(const tracker_hits& hits, const spill_slice& slice,
                                            std::size_t slice_index) {
    auto const& tracker     = instance<geoinfo>().tracker();
    auto const& calibration = instance<tracker_calibration>();
    auto const& kalman      = instance<tracker_kalman>();
    auto const& pion        = instance<particle_table>().at(s_pion);
    std::vector<kalman::located_hit> located;
    for (auto const& key : slice.hits) {
      located.push_back(kalman::make_located_hit(key, hits, tracker, calibration));
    }
    auto const points   = build_space_points(located, m_settings.triplets.time_tolerance, m_settings.max_point_chi2);
    auto const triplets = join_points(points, kalman.propagation().field, m_settings.triplets);
    std::vector<seed> seeds;
    for (auto const& triplet : triplets) {
      auto const triplet_hits = hits_of(triplet);
      auto const fit          = fit_time(triplet.line, triplet_hits, pion, kalman, m_settings.time_fit);
      if (fit && is_good(*fit, slice.interval)) {
        seeds.push_back(make_seed(*fit, triplet_hits, hits, slice_index));
      }
    }
    std::stable_sort(seeds.begin(), seeds.end(),
                     [](const seed& a, const seed& b) { return a.chi2 / a.ndf < b.chi2 / b.ndf; });
    UFW_DEBUG("{}: slice {}: {} hits, {} points, {} triplets, {} seeds.", s_name, slice_index, located.size(),
              points.size(), triplets.size(), seeds.size());
    return seeds;
  }

  void seed_finder::run() {
    auto const& hits   = get<tracker_hits>("hits");
    auto const& slices = get<spill_slices>("slices");
    auto& output       = set<seeds>("seeds");
    output.clear();
    for (std::size_t i = 0; i < slices.size(); ++i) {
      for (auto& found : find_seeds(hits, slices[i], i)) {
        output.push_back(std::move(found));
      }
    }
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::seed_finder)
