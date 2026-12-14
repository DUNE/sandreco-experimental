#include "tracker_track_finder.hpp"

#include "../seed_finder/settings_reader.hpp"

#include <common/timerange.h>
#include <geoinfo/geoinfo.hpp>
#include <kalman/engine.hpp>
#include <kalman/hypothesis.hpp>
#include <kalman/measurement.hpp>
#include <kalman/track_conversion.hpp>
#include <particle_table/particle_table.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/time_windows.h>
#include <tracker/track.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_track_finder
   *
   * \brief Finds the tracks of each time window of the tracker from the seeds: all the hits of each track, upstream
   *        and downstream of its seed, fitted with the DAF.
   *
   * The third step of the tracker pattern recognition, after the time windows of sand::tracker::spill_slicer and the
   * seeds of sand::tracker::seed_finder. It works window by window (sand::tracker::hits_per_window()): a track never
   * takes hits of another window. The common part is in finding.hpp, the algorithm-specific step in road_daf.hpp;
   * docs/tracker/pattern_recognition.md, section "Track finding", has the studies behind the defaults.
   *
   * **Common part** (sand::tracker::finding::find_tracks()):
   * 1. The seeds of the window are tried by chi2 / ndf of kalman::seed_quality(), increasing, then ndf, decreasing,
   *    then by the keys of their hits and their position (sand::tracker::finding::order_seeds()).
   * 2. A seed with more than `max_used_fraction` of its hits used by accepted tracks is skipped; otherwise the
   *    algorithm step runs on the free hits of the window (all of them with `allow_shared_hits`).
   * 3. A candidate whose DAF outcome is ok is reduced to its assigned hits (the weight of a hit, the sum of the DAF
   *    weights of its two sides, above `used_weight`) and refitted with the same prior, starting from its weights.
   *    It is accepted if the refit is ok, has at least `min_wires` distinct wires with a hit of weight above
   *    `used_weight`, and chi2 / ndf at most `max_chi2_ndf`. Its hits are then used; hits with a low weight in the
   *    first fit are not in the track and stay free.
   * 4. After all the seeds, new seeds are built on the free hits by the code of the seed finder
   *    (seeding::build_seeds(), with the settings of the group `seeding`) and tried in the same way, up to
   *    `max_iterations` passes in all; an iteration that accepts no track ends the search. A triplet whose
   *    kalman::seed_quality() fails gives no seed, as in the seed finder; the job count is in the log of each event.
   *
   * **Road + DAF** (`algorithm` "road_daf", sand::tracker::finding::road_daf()): from the seed state with its
   * covariance, propagated plane by plane upstream and downstream with the session of the engine (field and
   * material, pion hypothesis), the free hits of each plane within the distance gate (maximum drift radius plus
   * `road_sigmas` standard deviations of the predicted position across the wire) and the time gate (crossing-time
   * interval of the hit within `road_time_tolerance` of the predicted time) give the candidates of a site, two per
   * hit. A direction stops when the propagation fails, after more than `max_missing_stations` consecutive stations
   * without a gated hit, or at the end of the tracker; the first road also after `road_first_stations` stations on
   * each side of the seed. The DAF (settings of the engine) fits the sites with the seed as prior; with `road_passes`
   * 2 the road is made again around the smoothed states of the fit, over the whole tracker, and fitted again with the
   * fit as prior (the q/p of a seed is too uncertain for a fit of the whole tracker from it).
   *
   * **Output.** One sand::tracker::track per accepted candidate, in the order of the windows and of acceptance: the
   * fit with the pion hypothesis (s_fit_hypothesis) and the direction `direction`, converted with
   * kalman::to_tracker_track(). Choosing the direction from the hits (tracks that stop) is step 20. The track has no
   * field of the finder: the iteration and the seed of a track are not stored.
   *
   * \subsection Configuration
   * Every key is optional; unknown keys, also in the group `seeding`, are rejected with std::invalid_argument, as are
   * values out of their range. The reason of each default is in the documentation of
   * sand::tracker::tracker_track_finder::settings and in docs/tracker/pattern_recognition.md.
   *
   * | Name                   | Type    | Default    | Description                                                    |
   * |------------------------|---------|------------|----------------------------------------------------------------|
   * | `algorithm`            | string  | "road_daf" | Algorithm-specific step: "road_daf"                            |
   * | `direction`            | string  | "along"    | Direction of the fits: "along" or "against" the motion         |
   * | `road_sigmas`          | double  | 3          | Distance gate in standard deviations of the prediction, > 0    |
   * | `road_time_tolerance`  | double  | 10         | Tolerance of the time gate [ns], >= 0                          |
   * | `max_missing_stations` | integer | 2          | Consecutive stations without a gated hit that stop, >= 0       |
   * | `road_passes`          | integer | 2          | Roads and fits per seed (1: no road from the fit), >= 1        |
   * | `road_first_stations`  | integer | 6          | Stations of the first road per side; 0: all, > 0: passes >= 2  |
   * | `used_weight`          | double  | 0.5        | Least weight of an assigned hit, in [0, 1)                     |
   * | `min_wires`            | integer | 7          | Least number of assigned wires, >= 7 (ndf >= 1)                |
   * | `max_chi2_ndf`         | double  | 5          | Largest chi2 / ndf of an accepted track, > 0                   |
   * | `max_used_fraction`    | double  | 0.2        | Largest fraction of used hits of a seed tried, in [0, 1]       |
   * | `max_iterations`       | integer | 2          | Passes over the seeds (1: no reseeding), >= 1                  |
   * | `allow_shared_hits`    | bool    | false      | Whether a used hit stays available to later candidates         |
   * | `seeding`              | object  | {}         | Reseeding: the keys of sand::tracker::seed_finder              |
   *
   * The group `seeding` must match the configuration of sand::tracker::seed_finder in the same job, so that the
   * reseeding builds the seeds that the seed finder would build on the same hits: ufw has no way to share a block of
   * configuration between two processes, so the two blocks are read by the same function and their equality is the
   * duty of the configuration.
   *
   * \subsection Dependencies
   * | Type                            | Comment                                                       |
   * |---------------------------------|---------------------------------------------------------------|
   * | `sand::geoinfo`                 | Stations, planes and wires of the tracker; the field          |
   * | `sand::tracker::kalman::engine` | Session for the propagations and the fits: calibration, DAF   |
   * | `sand::particle_table`          | The pion hypothesis of the fits                               |
   *
   * \subsection Requirements
   * | Name         | Type                          | Comment                                                   |
   * |--------------|-------------------------------|-----------------------------------------------------------|
   * | `hits`       | `sand::tracker::tracker_hits` | `tracker_hits_store`, from sand::tracker::tracker_hit_builder |
   * | `timeranges` | `sand::reco::timeranges`      | The time windows, from sand::tracker::spill_slicer        |
   * | `seeds`      | `sand::tracker::seeds`        | The seeds of the windows, from sand::tracker::seed_finder |
   *
   * \subsection Products
   * | Name     | Type                    | Comment                                  |
   * |----------|-------------------------|------------------------------------------|
   * | `tracks` | `sand::tracker::tracks` | The tracks of all the windows, see above |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::tracker_track_finder" : {},
   *   "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges", "seeds" : "tracker_seeds" },
   *   "prods" : { "tracks" : "tracker_tracks" }
   * }
   * \endcode
   */
  tracker_track_finder::tracker_track_finder()
    : process({{"hits", "sand::tracker::tracker_hits"},
               {"timeranges", "sand::reco::timeranges"},
               {"seeds", "sand::tracker::seeds"}},
              {{"tracks", "sand::tracker::tracks"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::tracker_track_finder";

  } // namespace

  void tracker_track_finder::configure(const ufw::config& cfg) {
    namespace kf = sand::tracker::kalman;
    namespace sr = sand::tracker::settings_reader;
    process::configure(cfg);
    sr::check_keys(cfg, s_name, "",
                   {"algorithm", "direction", "road_sigmas", "road_time_tolerance", "max_missing_stations",
                    "road_passes", "road_first_stations", "used_weight", "min_wires", "max_chi2_ndf",
                    "max_used_fraction", "max_iterations", "allow_shared_hits", "seeding"});
    settings s;
    s.algorithm                 = static_cast<algorithm_kind>(sr::choice_or(cfg, s_name, "algorithm", 0, {"road_daf"}));
    s.direction                 = sr::choice_or(cfg, s_name, "direction", 0, {"along", "against"}) == 0
                                    ? kf::fit_direction::along_motion
                                    : kf::fit_direction::against_motion;
    s.road.sigmas               = sr::number_or(cfg, s_name, "road_sigmas", s.road.sigmas, 0., false);
    s.road.time_tolerance       = sr::number_or(cfg, s_name, "road_time_tolerance", s.road.time_tolerance, 0., true);
    s.road.max_missing_stations = sr::integer_or(cfg, s_name, "max_missing_stations", s.road.max_missing_stations, 0);
    s.road.passes               = sr::integer_or(cfg, s_name, "road_passes", s.road.passes, 1);
    s.road.first_stations       = sr::integer_or(cfg, s_name, "road_first_stations", s.road.first_stations, 0);
    // A limited first road needs a second one to reach the whole tracker
    if (s.road.first_stations > 0 && s.road.passes < 2) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'road_first_stations' {} limits the first road, 'road_passes' must then be at least "
                             "2 (or 'road_first_stations' 0), got {}.",
                             s_name, s.road.first_stations, s.road.passes));
    }
    // The DAF weights are in [0, 1]: a threshold of 1 or more would assign no hit
    s.used_weight = sr::number_or(cfg, s_name, "used_weight", s.used_weight, 0., true);
    if (!(s.used_weight < 1.)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'used_weight' must be below 1, got {}.", s_name, s.used_weight));
    }
    // At least one degree of freedom: 6 parameters + 1
    s.min_wires = static_cast<std::size_t>(
        sr::integer_or(cfg, s_name, "min_wires", static_cast<int>(s.min_wires), static_cast<int>(kf::s_dim) + 1));
    s.max_chi2_ndf      = sr::number_or(cfg, s_name, "max_chi2_ndf", s.max_chi2_ndf, 0., false);
    s.max_used_fraction = sr::number_or(cfg, s_name, "max_used_fraction", s.max_used_fraction, 0., true, 1.);
    s.max_iterations    = sr::integer_or(cfg, s_name, "max_iterations", s.max_iterations, 1);
    s.allow_shared_hits = sr::boolean_or(cfg, s_name, "allow_shared_hits", s.allow_shared_hits);
    s.seeding           = seeding::parse_settings(cfg.contains("seeding") ? cfg.at("seeding") : ufw::json::object(),
                                                  fmt::format("{} (group 'seeding')", s_name));
    m_settings          = s;
  }

  void tracker_track_finder::prepare() {
    namespace kf        = sand::tracker::kalman;
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    m_layout            = seeding::station_layout(tracker);
    // Planes: the wires of a station grouped by z, within the tolerance of a wire plane
    std::vector<std::tuple<std::size_t, double, const sand::geoinfo::tracker_info::wire*>> wires;
    for (auto const& st : tracker.stations()) {
      for (auto const& w : st->wires) {
        wires.emplace_back(m_layout.place(*w).station, kf::to_wire_geometry(*w).z(), w.get());
      }
    }
    std::stable_sort(wires.begin(), wires.end(), [](const auto& a, const auto& b) {
      return std::get<0>(a) != std::get<0>(b) ? std::get<0>(a) < std::get<0>(b) : std::get<1>(a) < std::get<1>(b);
    });
    m_planes.clear();
    m_plane_of.clear();
    for (auto const& [station, z, w] : wires) {
      if (m_planes.empty() || m_planes.back().station != station
          || !(std::abs(z - m_planes.back().z) <= kf::s_wire_plane_tolerance)) {
        m_planes.push_back({z, station});
      }
      m_plane_of[w] = m_planes.size() - 1;
    }
    for (std::size_t p = 1; p < m_planes.size(); ++p) {
      if (!(m_planes[p].z > m_planes[p - 1].z)) {
        UFW_ERROR("{}: the wire planes of the tracker are not ordered in z by station: plane {} at z = {} mm (station "
                  "{}) follows z = {} mm (station {}).",
                  s_name, p, m_planes[p].z, m_planes[p].station, m_planes[p - 1].z, m_planes[p - 1].station);
      }
    }
    m_session  = instance<kf::engine>().make_session();
    m_probe    = geo.make_field_probe();
    m_hyp      = kf::hypothesis_from_pdg(instance<sand::particle_table>(), s_fit_hypothesis);
    m_prepared = true;
  }

  /// \brief Finds the tracks of the time windows of the current context.
  void tracker_track_finder::run() {
    namespace kf        = sand::tracker::kalman;
    auto const& hits    = get<tracker_hits>("hits");
    auto const& windows = get<reco::timeranges>("timeranges");
    auto const& input   = get<seeds>("seeds");
    auto& output        = set<tracks>("tracks");
    output.clear();
    if (!m_prepared) {
      prepare();
    }
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    auto const& s       = m_settings;
    auto const keys     = hits_per_window(hits, windows);
    std::vector<std::vector<seed>> seeds_of(windows.size());
    for (auto const& sd : input) {
      if (sd.window >= windows.size()) {
        UFW_ERROR("{}: a seed is in window {}, the context has {} windows.", s_name, sd.window, windows.size());
      }
      seeds_of[sd.window].push_back(sd);
    }
    finding::finder_config const cfg{s.used_weight,       s.min_wires,      s.max_chi2_ndf,
                                     s.max_used_fraction, s.max_iterations, s.allow_shared_hits};
    finding::algorithm_step const step = [&](const seed& sd, const finding::window_hits& wh,
                                             const std::vector<bool>& available, kf::session& kfs) {
      return finding::road_daf(sd, m_planes, wh, available, kfs, m_hyp, s.direction, s.road);
    };
    std::size_t const before = m_tracks;
    for (std::size_t iw = 0; iw < windows.size(); ++iw) {
      finding::window_hits wh;
      for (auto const& key : keys[iw]) {
        auto const& h = hits[key.get()];
        auto const& w = tracker.wire_at(h.channel());
        auto const it = m_plane_of.find(&w);
        if (it == m_plane_of.end()) {
          UFW_ERROR("{}: the wire of channel {} is not in the stations of the tracker.", s_name, h.channel());
        }
        wh.add({key.get(), kf::to_wire_geometry(w), w.max_radius, h.tdc(), h.t().earliest(), h.t().latest(), it->second,
                m_layout.place(w).id});
      }
      finding::reseeder const reseed = [&](const std::vector<std::size_t>& free) {
        std::vector<tracker_hits_index> free_keys;
        free_keys.reserve(free.size());
        for (auto p : free) {
          free_keys.push_back(hits.key(p));
        }
        return seeding::build_seeds(hits, free_keys, iw, windows[iw], tracker, m_layout, m_probe, m_session, s.seeding,
                                    m_reseed_counters);
      };
      for (auto& a : finding::find_tracks(seeds_of[iw], wh, step, reseed, m_session, cfg, m_counters)) {
        auto const& c         = a.track;
        int const z_direction = c.prior.direction;
        output.push_back(kf::to_tracker_track(c.track, c.outcome, s_fit_hypothesis, z_direction, c.direction, hits,
                                              m_session.calibration()));
        ++m_tracks;
      }
    }
    auto const list = [](const std::vector<std::size_t>& v) {
      std::string out;
      for (auto n : v) {
        out += fmt::format("{}{}", out.empty() ? "" : ", ", n);
      }
      return "[" + out + "]";
    };
    UFW_INFO("{}: {} tracks in this event; in the job {} tracks from {} seeds tried: {} skipped for their used hits, "
             "{} without a candidate, {} fits failed, {} with too few wires, {} above the chi2 cut; accepted per "
             "iteration {}, seeds per iteration {}; {} fitted triplets of the reseeding dropped because "
             "seed_quality() failed.",
             s_name, m_tracks - before, m_tracks, m_counters.seeds, m_counters.skipped_used, m_counters.no_candidate,
             m_counters.fit_failed, m_counters.few_wires, m_counters.bad_chi2, list(m_counters.accepted),
             list(m_counters.new_seeds), m_reseed_counters.quality_failed);
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::tracker_track_finder)
