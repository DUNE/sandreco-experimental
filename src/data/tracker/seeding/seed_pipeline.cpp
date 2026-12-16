#include "seed_pipeline.hpp"

#include <kalman/state.hpp>
#include <kalman/track_conversion.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <optional>
#include <stdexcept>
#include <utility>

namespace sand::tracker::seeding {

  namespace kf = sand::tracker::kalman;

  station_layout::station_layout(const sand::geoinfo::tracker_info& tracker) {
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
    std::size_t id = 0;
    for (std::size_t k = 0; k < by_z.size(); ++k) {
      auto const& st = *stations[by_z[k].second];
      // Views: the distinct directions of the wires, ordered by angle
      std::vector<double> angles;
      auto const angle = [](const sand::geoinfo::tracker_info::wire& w) {
        auto const d = w.direction();
        return std::atan2(d.y(), d.x());
      };
      for (auto const& w : st.wires) {
        double const a = angle(*w);
        if (std::none_of(angles.begin(), angles.end(), [&](double b) { return std::abs(a - b) < s_same_direction; })) {
          angles.push_back(a);
        }
      }
      std::sort(angles.begin(), angles.end());
      for (auto const& w : st.wires) {
        double const a = angle(*w);
        auto const v =
            std::find_if(angles.begin(), angles.end(), [&](double b) { return std::abs(a - b) < s_same_direction; })
            - angles.begin();
        m_places[w.get()] = wire_place{k, static_cast<std::size_t>(v), id++};
      }
    }
    m_stations = by_z.size();
  }

  const wire_place& station_layout::place(const sand::geoinfo::tracker_info::wire& w) const {
    auto const it = m_places.find(&w);
    if (it == m_places.end()) {
      UFW_ERROR("sand::tracker::seeding::station_layout: the wire {} is not in the stations of the tracker.",
                static_cast<const void*>(&w));
    }
    return it->second;
  }

  std::vector<seed> build_seeds(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                std::size_t window, const reco::timerange& range,
                                const sand::geoinfo::tracker_info& tracker, const station_layout& layout,
                                sand::field_probe& probe, kf::session& kfs, const pipeline_settings& s,
                                build_counters& counters) {
    if (auto const problem = check(s)) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("sand::tracker::seeding::build_seeds: {}", *problem));
    }
    std::vector<seed> output;
    // The hits, with their wires
    std::vector<seed_hit> in;
    std::vector<const sand::geoinfo::tracker_info::wire*> wire_of;
    std::unordered_map<std::uint64_t, kf::wire_geometry> geometry_of; // channel -> wire, for seed_quality()
    for (auto const& key : keys) {
      auto const& h = hits[key.get()];
      auto const& w = tracker.wire_at(h.channel());
      auto const& p = layout.place(w);
      auto const g  = kf::to_wire_geometry(w);
      in.push_back(seed_hit{key.get(), g, w.max_radius, h.tdc(), p.station, p.view, p.id});
      wire_of.push_back(&w);
      geometry_of.emplace(h.channel().raw, g);
    }
    kf::wire_lookup const lookup = [&](const hit& h) { return geometry_of.at(h.channel().raw); };
    auto const groups =
        make_groups(in, [&](std::size_t a, std::size_t b) { return wire_of[a]->is_adjacent(wire_of[b]); });
    // Points, station by station; their groups as positions in groups
    std::vector<station_point> points;
    for (std::size_t begin = 0; begin < groups.size();) {
      std::size_t end = begin;
      while (end < groups.size() && groups[end].station == groups[begin].station) {
        ++end;
      }
      std::vector<wire_group> const one(groups.begin() + begin, groups.begin() + end);
      for (auto p : make_station_points(one, s.points)) {
        for (auto& g : p.groups) {
          g += begin;
        }
        points.push_back(std::move(p));
      }
      begin = end;
    }
    std::stable_sort(points.begin(), points.end(),
                     [](const station_point& a, const station_point& b) { return a.station < b.station; });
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
      fit_result fit;
      seed sd;        // The seed, its chi2 and ndf from kalman::seed_quality()
      double quality; // sd.chi2 / sd.ndf
    };
    std::vector<bool> used(points.size(), false);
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
        auto const b     = probe.field_at(sand::pos_3d(p3.x, p3.y, p3.z));
        auto const frame = make_bending_frame({b.x(), b.y(), b.z()}, s.bending_min_sin);
        // The starts of the fit are moved along the bending coordinate, across the wires
        double const vn = std::hypot(frame.v[0], frame.v[1]);
        std::array<double, 2> const shift{frame.v[0] / vn, frame.v[1] / vn};
        std::optional<candidate> best;
        for (auto& t : make_triplets(points, last, used, frame, z_seed, s.triplets)) {
          auto wires = wires_of(t.points);
          if (wires.size() < s.min_wires) {
            continue;
          }
          std::vector<seed_hit> fit_in;
          for (auto m : wires) {
            fit_in.push_back(in[m]);
          }
          auto fit = fit_seed(t.state, fit_in, kfs, s.fit, shift);
          if (!fit.ok) {
            continue;
          }
          double const qop = fit.state.par[kf::QOP];
          double const t0  = fit.state.par[kf::T];
          // |q/p| above 1 / min_momentum
          if (std::abs(qop) * s.min_momentum > 1.
              || !time_in_window(t0, range.earliest(), range.latest(), s.window_tolerance)) {
            continue;
          }
          // The seed: the fitted state on the hits of the fit, one per wire, by position in the store
          seed sd;
          kf::set_seed_state(sd, fit.state);
          sd.window = window;
          std::vector<std::size_t> pos;
          for (auto m : wires) {
            pos.push_back(in[m].hit);
          }
          std::sort(pos.begin(), pos.end());
          for (auto p : pos) {
            sd.hits.push_back(hits.key(p));
          }
          // The stored quality is the one of the contract; the chi2 of the fit only steered the search
          auto const q = kf::seed_quality(sd, hits, lookup, kfs);
          if (!q.ok()) {
            // A failure that depends on the data: the triplet gives no seed
            ++counters.quality_failed;
            UFW_DEBUG("{}", q.reason);
            continue;
          }
          sd.chi2            = q.chi2;
          sd.ndf             = q.ndf;
          double const chi2n = q.chi2 / q.ndf;
          if (!(chi2n <= s.max_chi2_ndf)) {
            continue;
          }
          if (!best || chi2n < best->quality) {
            best = candidate{t.points, std::move(fit), std::move(sd), chi2n};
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
        seed& sd       = c.sd;
        auto const& st = c.fit.state;
        sd.covariance.fill(0.);
        sd.set_cov(track::X, track::X, s.sigma_x * s.sigma_x);
        sd.set_cov(track::Y, track::Y, s.sigma_y * s.sigma_y);
        sd.set_cov(track::TX, track::TX, s.sigma_tx * s.sigma_tx);
        sd.set_cov(track::TY, track::TY, s.sigma_ty * s.sigma_ty);
        // q/p: the variance of the fit of the wires, which has no multiple scattering, scaled by the chi2 / ndf of
        // seed_quality() when above 1, plus a relative term for the scattering
        double const scale = std::max(1., c.quality);
        double const rel   = s.sigma_qop_relative * st.par[kf::QOP];
        double const vq    = std::max(st.cov(kf::QOP, kf::QOP) * scale + rel * rel, s.sigma_qop_min * s.sigma_qop_min);
        sd.set_cov(track::QOP, track::QOP, vq);
        sd.set_cov(track::T, track::T, st.cov(kf::T, kf::T) * scale + c.fit.ambiguity * c.fit.ambiguity);
        output.push_back(std::move(sd));
      }
      ip = first;
    }
    UFW_DEBUG("sand::tracker::seeding::build_seeds: window {}: {} hits, {} groups, {} points, {} seeds.", window,
              in.size(), groups.size(), points.size(), output.size());
    return output;
  }

} // namespace sand::tracker::seeding
