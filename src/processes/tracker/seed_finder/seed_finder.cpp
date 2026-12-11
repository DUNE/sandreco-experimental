#include "seed_finder.hpp"

#include <common/timerange.h>
#include <kalman/engine.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/time_windows.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <map>
#include <string_view>
#include <tuple>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed_finder
   *
   * \brief Builds track seeds from the station points of each time window of the tracker: an initial state with a
   *        wide covariance, its momentum from a circle in the bending plane and its time from the TDC of its wires.
   *
   * The second step of the tracker pattern recognition, after the time windows of sand::tracker::spill_slicer and
   * before the track finding. In each window (the hits of sand::tracker::hits_per_window()):
   *
   * 1. **Station points.** In each view of each station, hits on adjacent wires (sand::geoinfo::tracker_info::wire::
   *    is_adjacent(), restricted to one view) form a group. The groups of three views cross in a point if they agree
   *    within `points.max_chi2`; two groups of different views make a point flagged as two-view when neither is in a
   *    point of three views (seeding::make_station_points()). The views of a station are its distinct wire
   *    directions; the coordinate across the wires is measured by every view, the one along them only through the
   *    stereo angle, and the covariance of each point says so.
   * 2. **Triplets.** From the most downstream station, each unused point with points of two stations upstream, at most
   *    `triplets.max_gap` stations skipped: a straight line in the non-bending coordinate (cut `max_line_chi2`), a
   *    circle in the bending plane, the plane orthogonal to the field of sand::geoinfo at the last point, for the
   *    slopes and q/p (seeding::circle_state()). The motion is assumed downstream (+z).
   * 3. **Time.** The state and the time are fitted to the TDC of the wires of the triplet, one hit per wire, with the
   *    measurement model of the Kalman fit (sand::tracker::kalman::wire_time(), calibration of the engine) and the
   *    time of flight at beta = 1 (seeding::fit_seed()). For each wire the model gives the crossing time at the seed
   *    plane that explains its TDC; the time of the seed is their least-squares mean with the fitted state. The sides
   *    of the wires passed are not known: the fit starts from the triplet state and from copies of it moved by
   *    `fit.start_offsets` [mm] along the bending coordinate (the one that all the views measure), and keeps the
   *    smallest chi2. The variance of the time is that of the fit, scaled by chi2 / ndf when above 1, plus the square
   *    of the largest time difference of the other starts within `fit.ambiguity_chi2` of the best chi2. A seed whose
   *    time is outside its window by more than `window_tolerance`, whose fit fails, has chi2 / ndf above
   *    `max_chi2_ndf`, fewer than `min_wires` wires or a momentum below `min_momentum` is rejected. Of the triplets
   *    ending on one point, the one with the smallest chi2 / ndf is kept; the seeds of a station are accepted by
   *    increasing chi2 / ndf, each with points not yet in a seed if `unique_points`.
   * 4. **Covariance.** Diagonal: `covariance.position` for x and y, `covariance.slope` for tx and ty; for q/p the
   *    variance of the fit of step 3 (scaled as the time) plus (`covariance.qop_relative` q/p)^2 for the multiple
   *    scattering, which the fit does not model, at least `covariance.qop_min`^2; for t the variance of step 3.
   *
   * The seeds are ordered by window, then in the order they are accepted: by station from downstream, then by chi2 /
   * ndf, then by point. The order and the values depend on the hits only. See docs/tracker/pattern_recognition.md,
   * section "Seeds", for the studies behind the defaults.
   *
   * \subsection Configuration
   * Every key is optional; unknown keys, in the top level or in a group, are rejected.
   *
   * | Name                      | Type    | Default    | Description                                                 |
   * |---------------------------|---------|------------|-------------------------------------------------------------|
   * | `points.max_chi2`         | double  | 9          | Largest chi2 of the three views of a point (1 dof), > 0     |
   * | `points.min_crossing`     | double  | 0.05       | Least \|sin\| of the angle of two crossing views, in (0, 1] |
   * | `triplets.max_gap`        | integer | 1          | Stations that may be skipped in a triplet: 0 or 1           |
   * | `triplets.max_slope`      | double  | 2          | Largest slope between two points in the bending plane, > 0  |
   * | `triplets.max_line_chi2`  | double  | 9          | Largest chi2 of the line in the non-bending plane, > 0      |
   * | `fit.max_iterations`      | integer | 10         | Largest number of iterations of the fit, >= 1               |
   * | `fit.convergence`         | double  | 0.01       | Change of the time that stops the fit [ns], > 0             |
   * | `fit.prior_position`      | double  | 20         | Prior of the fit on x and y of the triplet [mm], > 0        |
   * | `fit.prior_slope`         | double  | 0.5        | Prior of the fit on tx and ty, > 0                          |
   * | `fit.prior_qop`           | double  | 0.01       | Prior of the fit on q/p [1/MeV], > 0                        |
   * | `fit.start_offsets`       | array   | [0, -4, 4] | Shifts of the starts of the fit [mm]; finite, nonempty      |
   * | `fit.ambiguity_chi2`      | double  | 4          | chi2 above the best for an ambiguous start, >= 0            |
   * | `min_wires`               | integer | 7          | Least number of wires of a seed, >= 6                       |
   * | `max_chi2_ndf`            | double  | 10         | Largest chi2 / ndf of the fit of the wires, > 0             |
   * | `min_momentum`            | double  | 20         | Least momentum of a seed [MeV], > 0                         |
   * | `window_tolerance`        | double  | 10         | Largest distance of the time outside its window [ns], >= 0  |
   * | `unique_points`           | bool    | true       | A station point is in at most one seed                      |
   * | `covariance.position`     | double  | 5          | Standard deviation of x and y [mm], > 0                     |
   * | `covariance.slope`        | double  | 0.1        | Standard deviation of tx and ty, > 0                        |
   * | `covariance.qop_relative` | double  | 0.5        | Scattering term of q/p, relative to \|q/p\|, > 0            |
   * | `covariance.qop_min`      | double  | 1e-4       | Least standard deviation of q/p [1/MeV], > 0                |
   *
   * \subsection Dependencies
   * | Type                            | Comment                                                       |
   * |---------------------------------|---------------------------------------------------------------|
   * | `sand::geoinfo`                 | Stations, views and wires of the tracker; the field           |
   * | `sand::tracker::kalman::engine` | Reconstruction calibration and propagation settings           |
   *
   * \subsection Requirements
   * | Name         | Type                          | Comment                                                   |
   * |--------------|-------------------------------|-----------------------------------------------------------|
   * | `hits`       | `sand::tracker::tracker_hits` | `tracker_hits_store`, from sand::tracker::tracker_hit_builder |
   * | `timeranges` | `sand::reco::timeranges`      | The time windows, from sand::tracker::spill_slicer        |
   *
   * \subsection Products
   * | Name    | Type                   | Comment                                       |
   * |---------|------------------------|-----------------------------------------------|
   * | `seeds` | `sand::tracker::seeds` | The seeds of all the windows, see above       |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::seed_finder" : {},
   *   "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges" },
   *   "prods" : { "seeds" : "tracker_seeds" }
   * }
   * \endcode
   */
  seed_finder::seed_finder()
    : process({{"hits", "sand::tracker::tracker_hits"}, {"timeranges", "sand::reco::timeranges"}},
              {{"seeds", "sand::tracker::seeds"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seed_finder";

    /// Throw if cfg is not an object or has a key that is not in allowed.
    void check_keys(const ufw::json& cfg, std::string_view where, std::initializer_list<std::string_view> allowed) {
      if (!cfg.is_object()) {
        UFW_ERROR("{}: the configuration{} must be an object, got {}.", s_name, where, cfg.dump());
      }
      for (auto const& item : cfg.items()) {
        if (std::find(allowed.begin(), allowed.end(), item.key()) == allowed.end()) {
          UFW_ERROR("{}: unknown key '{}' in the configuration{}.", s_name, item.key(), where);
        }
      }
    }

    /// The number cfg[key] if present, else fallback; it must be finite and above lower (or at least, if inclusive).
    double number_or(const ufw::json& cfg, const char* key, double fallback, double lower, bool inclusive,
                     double upper = HUGE_VAL) {
      if (!cfg.contains(key)) {
        return fallback;
      }
      auto const& j = cfg.at(key);
      if (!j.is_number()) {
        UFW_ERROR("{}: '{}' must be a number, got {}.", s_name, key, j.dump());
      }
      double const v = j;
      if (!std::isfinite(v) || (inclusive ? !(v >= lower) : !(v > lower)) || !(v <= upper)) {
        UFW_ERROR("{}: '{}' must be a finite number {} {}{}, got {}.", s_name, key, inclusive ? ">=" : ">", lower,
                  std::isfinite(upper) ? fmt::format(" and <= {}", upper) : std::string{}, v);
      }
      return v;
    }

    /// The integer cfg[key] if present, else fallback; it must be in [lower, upper].
    long long integer_or(const ufw::json& cfg, const char* key, long long fallback, long long lower, long long upper) {
      if (!cfg.contains(key)) {
        return fallback;
      }
      auto const& j = cfg.at(key);
      if (!j.is_number_integer() || j.get<long long>() < lower || j.get<long long>() > upper) {
        UFW_ERROR("{}: '{}' must be an integer in [{}, {}], got {}.", s_name, key, lower, upper, j.dump());
      }
      return j.get<long long>();
    }

    /// The group cfg[key], an object with the allowed keys, or an empty object.
    ufw::json group(const ufw::json& cfg, const char* key, std::initializer_list<std::string_view> allowed) {
      if (!cfg.contains(key)) {
        return ufw::json::object();
      }
      check_keys(cfg.at(key), fmt::format(" group '{}'", key), allowed);
      return cfg.at(key);
    }

  } // namespace

  void seed_finder::configure(const ufw::config& cfg) {
    process::configure(cfg);
    check_keys(cfg, "",
               {"points", "triplets", "fit", "min_wires", "max_chi2_ndf", "min_momentum", "window_tolerance",
                "unique_points", "covariance"});
    settings s;
    auto const pts           = group(cfg, "points", {"max_chi2", "min_crossing"});
    s.points.max_chi2        = number_or(pts, "max_chi2", s.points.max_chi2, 0., false);
    s.points.min_crossing    = number_or(pts, "min_crossing", s.points.min_crossing, 0., false, 1.);
    auto const tri           = group(cfg, "triplets", {"max_gap", "max_slope", "max_line_chi2"});
    s.triplets.max_gap       = static_cast<int>(integer_or(tri, "max_gap", s.triplets.max_gap, 0, 1));
    s.triplets.max_slope     = number_or(tri, "max_slope", s.triplets.max_slope, 0., false);
    s.triplets.max_line_chi2 = number_or(tri, "max_line_chi2", s.triplets.max_line_chi2, 0., false);
    auto const fit           = group(cfg, "fit",
                                     {"max_iterations", "convergence", "prior_position", "prior_slope", "prior_qop",
                                      "start_offsets", "ambiguity_chi2"});
    s.fit.max_iterations     = static_cast<int>(integer_or(fit, "max_iterations", s.fit.max_iterations, 1, 1000));
    s.fit.convergence        = number_or(fit, "convergence", s.fit.convergence, 0., false);
    s.fit.prior_position     = number_or(fit, "prior_position", s.fit.prior_position, 0., false);
    s.fit.prior_slope        = number_or(fit, "prior_slope", s.fit.prior_slope, 0., false);
    s.fit.prior_qop          = number_or(fit, "prior_qop", s.fit.prior_qop, 0., false);
    if (fit.contains("start_offsets")) {
      auto const& o = fit.at("start_offsets");
      if (!o.is_array() || o.empty()) {
        UFW_ERROR("{}: 'start_offsets' must be a nonempty array of finite numbers [mm], got {}.", s_name, o.dump());
      }
      s.fit.start_offsets.clear();
      for (auto const& x : o) {
        if (!x.is_number() || !std::isfinite(x.get<double>())) {
          UFW_ERROR("{}: 'start_offsets' must be a nonempty array of finite numbers [mm], got {}.", s_name, o.dump());
        }
        s.fit.start_offsets.push_back(x.get<double>());
      }
    }
    s.fit.ambiguity_chi2 = number_or(fit, "ambiguity_chi2", s.fit.ambiguity_chi2, 0., true);
    s.min_wires          = static_cast<std::size_t>(integer_or(cfg, "min_wires", 7, 6, 1000000));
    s.max_chi2_ndf       = number_or(cfg, "max_chi2_ndf", s.max_chi2_ndf, 0., false);
    s.min_momentum       = number_or(cfg, "min_momentum", s.min_momentum, 0., false);
    s.window_tolerance   = number_or(cfg, "window_tolerance", s.window_tolerance, 0., true);
    if (cfg.contains("unique_points")) {
      if (!cfg.at("unique_points").is_boolean()) {
        UFW_ERROR("{}: 'unique_points' must be a boolean, got {}.", s_name, cfg.at("unique_points").dump());
      }
      s.unique_points = cfg.at("unique_points");
    }
    auto const cov       = group(cfg, "covariance", {"position", "slope", "qop_relative", "qop_min"});
    s.sigma_position     = number_or(cov, "position", s.sigma_position, 0., false);
    s.sigma_slope        = number_or(cov, "slope", s.sigma_slope, 0., false);
    s.sigma_qop_relative = number_or(cov, "qop_relative", s.sigma_qop_relative, 0., false);
    s.sigma_qop_min      = number_or(cov, "qop_min", s.sigma_qop_min, 0., false);
    m_settings           = s;
  }

  void seed_finder::prepare_geometry(const sand::geoinfo::tracker_info& tracker) {
    auto const& stations = tracker.stations();
    // Stations by the mean z of their wires, equal z by index
    std::vector<std::pair<double, std::size_t>> by_z;
    for (std::size_t s = 0; s < stations.size(); ++s) {
      double z = 0.;
      for (auto const& w : stations[s]->wires) {
        z += 0.5 * (w->head.z() + w->tail.z());
      }
      by_z.emplace_back(stations[s]->wires.empty() ? HUGE_VAL : z / static_cast<double>(stations[s]->wires.size()), s);
    }
    std::sort(by_z.begin(), by_z.end());
    m_station_of_order.clear();
    m_places.clear();
    std::size_t id = 0;
    for (std::size_t k = 0; k < by_z.size(); ++k) {
      m_station_of_order.push_back(by_z[k].second);
    }
    for (std::size_t k = 0; k < by_z.size(); ++k) {
      auto const& st = *stations[by_z[k].second];
      // Views: the distinct directions of the wires, ordered by angle
      std::vector<double> angles;
      auto const angle = [](const sand::geoinfo::tracker_info::wire& w) {
        auto const d = w.direction();
        return std::atan2(d.y(), d.x());
      };
      constexpr double same_direction = 1e-6; // rad: wires of one view are parallel up to rounding
      for (auto const& w : st.wires) {
        double const a = angle(*w);
        if (std::none_of(angles.begin(), angles.end(), [&](double b) { return std::abs(a - b) < same_direction; })) {
          angles.push_back(a);
        }
      }
      std::sort(angles.begin(), angles.end());
      for (auto const& w : st.wires) {
        double const a = angle(*w);
        auto const v =
            std::find_if(angles.begin(), angles.end(), [&](double b) { return std::abs(a - b) < same_direction; })
            - angles.begin();
        m_places[w.get()] = wire_place{k, static_cast<std::size_t>(v), id++};
      }
    }
    m_prepared = true;
  }

  /// \brief Fills the seeds of the time windows of the current context.
  void seed_finder::run() {
    namespace kf        = sand::tracker::kalman;
    auto const& hits    = get<tracker_hits>("hits");
    auto const& windows = get<reco::timeranges>("timeranges");
    auto& output        = set<seeds>("seeds");
    output.clear();
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    if (!m_prepared) {
      prepare_geometry(tracker);
      auto const& engine = instance<kf::engine>();
      m_calibration      = engine.calibration();
      m_propagator       = engine.propagator_settings();
      m_probe            = geo.make_field_probe();
    }
    auto const& s   = m_settings;
    auto const keys = hits_per_window(hits, windows);
    for (std::size_t iw = 0; iw < windows.size(); ++iw) {
      // The hits of the window, with their wires
      std::vector<seeding::seed_hit> in;
      std::vector<const sand::geoinfo::tracker_info::wire*> wire_of;
      for (auto const& key : keys[iw]) {
        auto const& h = hits[key.get()];
        auto const& w = tracker.wire_at(h.channel());
        auto const it = m_places.find(&w);
        if (it == m_places.end()) {
          UFW_ERROR("{}: the wire of channel {} is not in the stations of the tracker.", s_name, h.channel());
        }
        in.push_back(seeding::seed_hit{
            key.get(), kf::wire_geometry({w.head.x(), w.head.y(), w.head.z()}, {w.tail.x(), w.tail.y(), w.tail.z()}),
            w.max_radius, h.tdc(), it->second.station, it->second.view, it->second.id});
        wire_of.push_back(&w);
      }
      auto const groups =
          seeding::make_groups(in, [&](std::size_t a, std::size_t b) { return wire_of[a]->is_adjacent(wire_of[b]); });
      // Points, station by station; their groups as positions in groups
      std::vector<seeding::station_point> points;
      for (std::size_t begin = 0; begin < groups.size();) {
        std::size_t end = begin;
        while (end < groups.size() && groups[end].station == groups[begin].station) {
          ++end;
        }
        std::vector<seeding::wire_group> const one(groups.begin() + begin, groups.begin() + end);
        for (auto p : seeding::make_station_points(one, s.points)) {
          for (auto& g : p.groups) {
            g += begin;
          }
          points.push_back(std::move(p));
        }
        begin = end;
      }
      std::stable_sort(
          points.begin(), points.end(),
          [](const seeding::station_point& a, const seeding::station_point& b) { return a.station < b.station; });
      // One hit per wire of a set of points: the earliest TDC, then the first position
      auto const wires_of = [&](const std::array<std::size_t, 3>& tri) {
        std::map<std::size_t, std::size_t> best; // wire id -> position in in
        for (auto ip : tri) {
          for (auto ig : points[ip].groups) {
            for (auto m : groups[ig].members) {
              auto const [it, fresh] = best.emplace(in[m].wire_id, m);
              if (!fresh && std::make_pair(in[m].tdc, m) < std::make_pair(in[it->second].tdc, it->second)) {
                it->second = m;
              }
            }
          }
        }
        std::vector<std::size_t> pos;
        for (auto const& [id, m] : best) {
          pos.push_back(m);
        }
        std::sort(pos.begin(), pos.end());
        return pos;
      };
      auto const z_seed = [&](const std::array<std::size_t, 3>& tri) {
        double z = -HUGE_VAL;
        for (auto m : wires_of(tri)) {
          z = std::max(z, in[m].wire.z());
        }
        return z;
      };
      struct candidate {
        std::array<std::size_t, 3> points;
        seeding::fit_result fit;
        double line_chi2;
        double quality; // chi2 / ndf
        std::vector<std::size_t> wires;
      };
      std::vector<bool> used(points.size(), false);
      auto const& window = windows[iw];
      // Stations from downstream
      for (std::size_t ip = points.size(); ip > 0;) {
        std::size_t const station = points[ip - 1].station;
        std::size_t first         = ip - 1;
        while (first > 0 && points[first - 1].station == station) {
          --first;
        }
        std::vector<candidate> best_of_station;
        for (std::size_t last = first; last < ip; ++last) {
          if (used[last]) {
            continue;
          }
          auto const& p3   = points[last];
          auto const b     = m_probe.field_at(sand::pos_3d(p3.x, p3.y, p3.z));
          auto const frame = seeding::make_bending_frame({b.x(), b.y(), b.z()});
          // The starts of the fit are moved along the bending coordinate, across the wires
          double const vn = std::hypot(frame.v[0], frame.v[1]);
          std::array<double, 2> const shift{frame.v[0] / vn, frame.v[1] / vn};
          std::optional<candidate> best;
          for (auto& t : seeding::make_triplets(points, last, used, frame, z_seed, s.triplets)) {
            auto wires = wires_of(t.points);
            if (wires.size() < s.min_wires) {
              continue;
            }
            std::vector<seeding::seed_hit> fit_in;
            for (auto m : wires) {
              fit_in.push_back(in[m]);
            }
            auto fit = seeding::fit_seed(t.state, fit_in, m_probe, m_propagator, m_calibration, s.fit, shift);
            if (!fit.ok) {
              continue;
            }
            double const qop   = fit.state.par[kf::QOP];
            double const t0    = fit.state.par[kf::T];
            double const chi2n = fit.ndf > 0 ? fit.chi2 / fit.ndf : 0.;
            if (chi2n > s.max_chi2_ndf || std::abs(qop) * s.min_momentum > 1.
                || !seeding::time_in_window(t0, window.earliest(), window.latest(), s.window_tolerance)) {
              continue;
            }
            if (!best || chi2n < best->quality) {
              best = candidate{t.points, std::move(fit), t.line_chi2, chi2n, std::move(wires)};
            }
          }
          if (best) {
            best_of_station.push_back(std::move(*best));
          }
        }
        std::stable_sort(best_of_station.begin(), best_of_station.end(),
                         [](const candidate& a, const candidate& b) { return a.quality < b.quality; });
        for (auto& c : best_of_station) {
          if (s.unique_points && (used[c.points[0]] || used[c.points[1]] || used[c.points[2]])) {
            continue;
          }
          if (s.unique_points) {
            used[c.points[0]] = used[c.points[1]] = used[c.points[2]] = true;
          }
          seed sd;
          auto const& st = c.fit.state;
          sd.z           = st.z;
          sd.z_direction = st.direction;
          sd.window      = iw;
          for (std::size_t k = 0; k < track::state_size; ++k) {
            sd.state[k] = st.par[k];
          }
          sd.covariance.fill(0.);
          sd.set_cov(track::X, track::X, s.sigma_position * s.sigma_position);
          sd.set_cov(track::Y, track::Y, s.sigma_position * s.sigma_position);
          sd.set_cov(track::TX, track::TX, s.sigma_slope * s.sigma_slope);
          sd.set_cov(track::TY, track::TY, s.sigma_slope * s.sigma_slope);
          // q/p: the variance of the fit of the wires, which has no multiple scattering, plus a relative term for it
          double const scale = c.fit.ndf > 0 ? std::max(1., c.fit.chi2 / c.fit.ndf) : 1.;
          double const rel   = s.sigma_qop_relative * st.par[kf::QOP];
          double const vq = std::max(st.cov(kf::QOP, kf::QOP) * scale + rel * rel, s.sigma_qop_min * s.sigma_qop_min);
          sd.set_cov(track::QOP, track::QOP, vq);
          sd.set_cov(track::T, track::T, st.cov(kf::T, kf::T) * scale + c.fit.ambiguity * c.fit.ambiguity);
          // Every hit of the groups of the points, by position in the store
          std::vector<std::size_t> pos;
          for (auto ip3 : c.points) {
            sd.stations.push_back(m_station_of_order[points[ip3].station]);
            sd.views.push_back(points[ip3].views());
            for (auto ig : points[ip3].groups) {
              for (auto m : groups[ig].members) {
                pos.push_back(in[m].hit);
              }
            }
          }
          std::sort(pos.begin(), pos.end());
          pos.erase(std::unique(pos.begin(), pos.end()), pos.end());
          for (auto p : pos) {
            sd.hits.push_back(hits.key(p));
          }
          sd.line_chi2   = c.line_chi2;
          sd.chi2        = c.fit.chi2;
          sd.ndf         = c.fit.ndf;
          sd.time_spread = c.fit.time_spread;
          output.push_back(std::move(sd));
        }
        ip = first;
      }
      UFW_DEBUG("{}: window {}: {} hits, {} groups, {} points.", s_name, iw, in.size(), groups.size(), points.size());
    }
    UFW_DEBUG("{}: {} windows, {} seeds.", s_name, windows.size(), output.size());
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::seed_finder)
