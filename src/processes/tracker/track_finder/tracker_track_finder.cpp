#include "tracker_track_finder.hpp"


#include <common/timerange.h>
#include <geoinfo/geoinfo.hpp>
#include <kalman/engine.hpp>
#include <kalman/hypothesis.hpp>
#include <kalman/measurement.hpp>
#include <kalman/track_conversion.hpp>
#include <particle_table/particle_table.hpp>
#include <seeding/seed_builder.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/time_windows.h>
#include <tracker/track.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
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
   * docs/tracker/pattern_recognition.md, section "Track finding", has the studies behind the settings.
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
   * 4. After all the seeds, new seeds are built on the free hits by the global sand::tracker::seeding::seed_builder,
   *    the seed building of sand::tracker::seed_finder with the same settings, and tried in the same way, up to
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
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are those
   * of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                   | Type     | Unit     | Range              | Description                            |
   * |------------------------|----------|----------|--------------------|----------------------------------------|
   * | `algorithm`            | `string` |          | "road_daf"         | Algorithm-specific step                |
   * | `direction`            | `string` |          | "along", "against" | Direction of the fits, to the motion   |
   * | `road_sigmas`          | `double` |          | > 0                | Distance gate, standard deviations     |
   * | `road_time_tolerance`  | `double` | ns       | >= 0               | Tolerance of the time gate             |
   * | `max_missing_stations` | `int`    | stations | >= 0               | Stations without a gated hit, to stop  |
   * | `road_passes`          | `int`    |          | >= 1               | Roads and fits per seed                |
   * | `road_first_stations`  | `int`    | stations | >= 0 (*)           | First road, stations per side; 0: all  |
   * | `used_weight`          | `double` |          | [0, 1)             | Least weight of an assigned hit        |
   * | `min_wires`            | `int`    | wires    | >= 7 (ndf >= 1)    | Least number of assigned wires         |
   * | `max_chi2_ndf`         | `double` |          | > 0                | Largest chi2 / ndf of a track          |
   * | `max_used_fraction`    | `double` |          | [0, 1]             | Largest used fraction of a seed tried  |
   * | `max_iterations`       | `int`    |          | >= 1               | Passes over the seeds; 1: no reseeding |
   * | `allow_shared_hits`    | `bool`   |          |                    | A used hit stays available             |
   *
   * (*) Above 0, `road_passes` must be at least 2: a limited first road needs a second one. Every number must be
   * finite.
   *
   * Reference values:
   *
   * | Name                   | Reference  | Justification                           |
   * |------------------------|------------|-----------------------------------------|
   * | `algorithm`            | "road_daf" | The only algorithm until step 18b (1)   |
   * | `direction`            | "along"    | Along the motion until step 20 (2)      |
   * | `road_sigmas`          | 3.0        | 3 sigma; measured, issue 190 (3)        |
   * | `road_time_tolerance`  | 10.0       | 3 sigma of the time resolution (4)      |
   * | `max_missing_stations` | 2          | Hand-chosen; measured, issue 190 (5)    |
   * | `road_passes`          | 2          | The least for road_first_stations (6)   |
   * | `road_first_stations`  | 6          | Measured, issue 190 (7)                 |
   * | `used_weight`          | 0.5        | More likely on the track than not (8)   |
   * | `min_wires`            | 7          | 6 parameters + 1: ndf >= 1 (9)          |
   * | `max_chi2_ndf`         | 5.0        | chi2 quantile; measured, issue 190 (10) |
   * | `max_used_fraction`    | 0.2        | Measured, issue 190 (11)                |
   * | `max_iterations`       | 2          | One reseeding; measured, issue 190 (12) |
   * | `allow_shared_hits`    | false      | Measured, issue 190 (13)                |
   *
   * (1) The only algorithm-specific step until the combinatorial Kalman filter (step 18b).
   *
   * (2) The fit along the motion. Choosing the direction from the hits, for the tracks that stop in the tracker, is
   * step 20.
   *
   * (3) The 99.73% quantile (3 sigma) of the position predicted across the wire, a Gaussian of one degree of freedom.
   * Measured, issue 190: 2 changes the efficiency by 0.2 points.
   *
   * (4) About 3 sigma of the 3.5 ns time resolution: the margin of the spill slicer (issue 188) and the window
   * tolerance of the seeds.
   *
   * (5) Hand-chosen: every station has three views, so a particle that crosses it leaves hits there unless a dead time
   * hides them. Measured, issue 190: 3 changes the efficiency by 0.3 points.
   *
   * (6) One short road from the seed and one over the whole tracker from its fit, the least that road_first_stations
   * allows. Measured, issue 190: 3 changes 1 primary of 1124.
   *
   * (7) The seed station and 5 on each side. Measured, issue 190, with the per-coordinate seed covariance: against 4 it
   * loses no primary of the single interactions (849 of 1124 in both) and 1 of 565 in the spills, and lowers the clones
   * by 6.6 points in the single interactions and 2.5 in the spills. 2 and 3 stations do not measure q/p well enough; 8
   * and 10 lose the particles that scatter or curl in the first stations; 0, the whole tracker from the seed, loses 11
   * points: the q/p of a seed is known to about 100% (docs/tracker/pattern_recognition.md, section "Track finding",
   * "Choice of the defaults").
   *
   * (8) The weight of a hit (the sum of the DAF weights of its two sides) is the probability that it belongs to the
   * track; above 0.5 it is more likely on the track than not.
   *
   * (9) 6 parameters + 1: the least number of wires for ndf >= 1, also the least value accepted, as for the seeds.
   *
   * (10) Above the 99.73% quantile of chi2 / ndf at the smallest ndf (3.0 at ndf = 7), with room for the pion
   * hypothesis on other particles; the scale of the cut of the seeds (issue 189). Measured, issue 190: from 3 to 10 the
   * efficiency and the clone rate change by at most 0.2 points.
   *
   * (11) Measured, issue 190: against 0.5, 3.5 points fewer clones in the single interactions and 3.0 in the spills,
   * with the same efficiency (a seed with some hits of an accepted track mostly gave a clone of it); below 0.2 the
   * clones change by less than 0.5 points and at 0 the efficiency falls by 0.4 points. A seed of an accepted track has
   * all its hits used, a seed of a neighbour shares a group of adjacent wires (3 of its 9 wires).
   *
   * (12) One reseeding on the free hits: 3 points of efficiency in the single interactions. Measured, issue 190: a
   * third pass finds 1 more primary of 1124.
   *
   * (13) A hit belongs to one track. Measured, issue 190: true gives more clones and fakes and no more efficiency.
   *
   * The reseeding has no settings here: it uses the global sand::tracker::seeding::seed_builder, as the seed finder,
   * so that it builds the seeds that the seed finder would build on the same hits. configure() asks for the builder,
   * so that an error of its configuration stops the job at configuration.
   *
   * A job with this module must list "sand::tracker::seeding::seed_builder" in "globals", with every key of the
   * Configuration section of sand::tracker::seeding::seed_builder, even without the seed finder. Without it,
   * configure() fails and ufw prints `Caught exception during configuration of task
   * sand::tracker::tracker_track_finder: [json.exception.out_of_range.403] key 'sand::tracker::seeding::seed_builder'
   * not found` (docs/tracker/configuration.md, section "The global of the seeds").
   *
   * \subsection Dependencies
   * | Type                                   | Comment                                                       |
   * |----------------------------------------|---------------------------------------------------------------|
   * | `sand::geoinfo`                        | Planes and wires of the tracker                               |
   * | `sand::tracker::seeding::seed_builder` | The reseeding, and the stations of the tracker by z           |
   * | `sand::tracker::kalman::engine`        | Session for the propagations and the fits: calibration, DAF   |
   * | `sand::particle_table`                 | The pion hypothesis of the fits                               |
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
   *   "sand::tracker::tracker_track_finder" : { "algorithm" : "road_daf", "direction" : "along", "road_sigmas" : 3.0,
   *     "road_time_tolerance" : 10.0, "max_missing_stations" : 2, "road_passes" : 2, "road_first_stations" : 6,
   *     "used_weight" : 0.5, "min_wires" : 7, "max_chi2_ndf" : 5.0, "max_used_fraction" : 0.2, "max_iterations" : 2,
   *     "allow_shared_hits" : false },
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

    /// The value of the key of cfg, which must be present.
    const ufw::json& required(const ufw::json& cfg, const char* key) {
      if (!cfg.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: the configuration must be an object of keys, got {}.", s_name, cfg.dump()));
      }
      if (!cfg.contains(key)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, key));
      }
      return cfg.at(key);
    }

    /// The finite number of the key, above lower (at least lower if inclusive) and at most upper.
    double number(const ufw::json& cfg, const char* key, double lower, bool inclusive,
                  double upper = std::numeric_limits<double>::infinity()) {
      auto const& j = required(cfg, key);
      double const v =
          j.is_number() ? j.get<double>() : std::numeric_limits<double>::quiet_NaN(); // NaN: fails the check below
      if (!std::isfinite(v) || (inclusive ? !(v >= lower) : !(v > lower)) || !(v <= upper)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be a finite number {} {}{}, got {}.", s_name, key, inclusive ? ">=" : ">",
                               lower, std::isfinite(upper) ? fmt::format(" and <= {}", upper) : std::string{},
                               j.dump()));
      }
      return v;
    }

    /// The integer of the key, at least lower, that fits in an int.
    int integer(const ufw::json& cfg, const char* key, int lower) {
      auto const& j      = required(cfg, key);
      constexpr auto top = std::numeric_limits<int>::max();
      if (!j.is_number_integer() || j.get<long long>() < lower || j.get<long long>() > top) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be an integer in [{}, {}], got {}.", s_name, key, lower, top, j.dump()));
      }
      return j.get<int>();
    }

    /// The boolean of the key.
    bool boolean(const ufw::json& cfg, const char* key) {
      auto const& j = required(cfg, key);
      if (!j.is_boolean()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be true or false, got {}.", s_name, key, j.dump()));
      }
      return j.get<bool>();
    }

    /// The position of the string of the key in names.
    std::size_t choice(const ufw::json& cfg, const char* key, std::initializer_list<const char*> names) {
      auto const& j = required(cfg, key);
      std::size_t k = 0;
      std::string list;
      for (auto const* n : names) {
        if (j.is_string() && j.get<std::string>() == n) {
          return k;
        }
        list += fmt::format("{}\"{}\"", list.empty() ? "" : ", ", n);
        ++k;
      }
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: '{}' must be one of {}, got {}.", s_name, key, list, j.dump()));
    }

  } // namespace

  void tracker_track_finder::configure(const ufw::config& cfg) {
    namespace kf = sand::tracker::kalman;
    process::configure(cfg);
    // Every key is required: no defaults in the code
    settings s;
    s.algorithm           = static_cast<algorithm_kind>(choice(cfg, "algorithm", {"road_daf"}));
    s.direction           = choice(cfg, "direction", {"along", "against"}) == 0 ? kf::fit_direction::along_motion
                                                                                : kf::fit_direction::against_motion;
    s.road.sigmas         = number(cfg, "road_sigmas", 0., false);
    s.road.time_tolerance = number(cfg, "road_time_tolerance", 0., true);
    s.road.max_missing_stations = integer(cfg, "max_missing_stations", 0);
    s.road.passes               = integer(cfg, "road_passes", 1);
    s.road.first_stations       = integer(cfg, "road_first_stations", 0);
    // A limited first road needs a second one to reach the whole tracker
    if (s.road.first_stations > 0 && s.road.passes < 2) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'road_first_stations' {} limits the first road, 'road_passes' must then be at least "
                             "2 (or 'road_first_stations' 0), got {}.",
                             s_name, s.road.first_stations, s.road.passes));
    }
    // The DAF weights are in [0, 1]: a threshold of 1 or more would assign no hit
    s.used_weight = number(cfg, "used_weight", 0., true);
    if (!(s.used_weight < 1.)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'used_weight' must be below 1, got {}.", s_name, s.used_weight));
    }
    // At least one degree of freedom: 6 parameters + 1
    s.min_wires         = static_cast<std::size_t>(integer(cfg, "min_wires", static_cast<int>(kf::s_dim) + 1));
    s.max_chi2_ndf      = number(cfg, "max_chi2_ndf", 0., false);
    s.max_used_fraction = number(cfg, "max_used_fraction", 0., true, 1.);
    s.max_iterations    = integer(cfg, "max_iterations", 1);
    s.allow_shared_hits = boolean(cfg, "allow_shared_hits");
    m_settings          = s;
    // The global is built at its first instance<>(): here, so that its configuration is checked before any event
    instance<seeding::seed_builder>();
  }

  void tracker_track_finder::prepare() {
    namespace kf        = sand::tracker::kalman;
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    // The stations by z of the seed building, so that the reseeding and the planes agree on them
    auto const& layout = instance<seeding::seed_builder>().layout();
    // Planes: the wires of a station grouped by z, within the tolerance of a wire plane
    std::vector<std::tuple<std::size_t, double, const sand::geoinfo::tracker_info::wire*>> wires;
    for (auto const& st : tracker.stations()) {
      for (auto const& w : st->wires) {
        wires.emplace_back(layout.place(*w).station, kf::to_wire_geometry(*w).z(), w.get());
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
    auto const& tracker = instance<sand::geoinfo>().tracker();
    auto const& builder = instance<seeding::seed_builder>();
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
                builder.layout().place(w).id});
      }
      finding::reseeder const reseed = [&](const std::vector<std::size_t>& free) {
        std::vector<tracker_hits_index> free_keys;
        free_keys.reserve(free.size());
        for (auto p : free) {
          free_keys.push_back(hits.key(p));
        }
        auto r = builder.build(hits, free_keys, iw, windows[iw], m_session);
        m_reseed_counters.quality_failed += r.counters.quality_failed;
        return std::move(r.seeds);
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
