#include "triplet_seeding.hpp"

#include <kalman/state.hpp>
#include <kalman/track_conversion.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <ufw/utils.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <unordered_map>
#include <utility>

namespace sand::tracker::seeding::triplets {

  namespace kf = sand::tracker::kalman;

  namespace {

    double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
      return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    std::array<double, 3> cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {
      return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

  } // namespace

  std::optional<kf::state> circle_state(const station_point& p1, const station_point& p2, const station_point& p3,
                                        const bending_frame& frame, double z_seed, double& line_chi2) {
    line_chi2 = s_nan;
    std::array<const station_point*, 3> p{&p1, &p2, &p3};
    std::array<double, 3> u{}, w{}, v{}, su2{};
    for (std::size_t k = 0; k < 3; ++k) {
      std::array<double, 3> const P{p[k]->x, p[k]->y, p[k]->z};
      u[k]   = dot(frame.b, P);
      w[k]   = dot(frame.w, P);
      v[k]   = dot(frame.v, P);
      su2[k] = frame.b[0] * frame.b[0] * p[k]->cov[0] + 2. * frame.b[0] * frame.b[1] * p[k]->cov[1]
             + frame.b[1] * frame.b[1] * p[k]->cov[2];
    }
    // Circle in (w, v)
    double const ax = w[1] - w[0], ay = v[1] - v[0], bx = w[2] - w[0], by = v[2] - v[0];
    double const cr = ax * by - ay * bx;
    double const la = std::hypot(ax, ay), lb = std::hypot(bx, by), lc = std::hypot(w[2] - w[1], v[2] - v[1]);
    if (!(la > 0.) || !(lb > 0.) || !(lc > 0.)) {
      return std::nullopt;
    }
    // Collinear up to rounding: |a x b| below a relative 1e-12, far above the double epsilon (2e-16) amplified by the
    // subtractions of coordinates of a few metres, far below any measurable curvature (sagitta 1e-9 mm over 1 m)
    bool const straight = std::abs(cr) <= 1e-12 * la * lb;
    double R = HUGE_VAL, cw = s_nan, cv = s_nan, tw, tv;
    std::array<double, 3> s{0., 0., 0.}; // arc lengths
    if (straight) {
      tw   = bx / lb;
      tv   = by / lb;
      s[1] = la;
      s[2] = lb;
    } else {
      double const d  = 2. * cr;
      double const a2 = ax * ax + ay * ay, b2 = bx * bx + by * by;
      double const ox = (by * a2 - ay * b2) / d, oy = (ax * b2 - bx * a2) / d;
      cw              = w[0] + ox;
      cv              = v[0] + oy;
      R               = std::hypot(ox, oy);
      double const rw = w[2] - cw, rv = v[2] - cv;
      // Tangent at the last point along the motion: counterclockwise if cr > 0
      if (cr > 0.) {
        tw = -rv / R;
        tv = rw / R;
      } else {
        tw = rv / R;
        tv = -rw / R;
      }
      auto const arc = [R](double chord) { return 2. * R * std::asin(std::min(1., chord / (2. * R))); };
      s[1]           = arc(la);
      s[2]           = s[1] + arc(lc);
    }
    if (!(tw > 0.)) {
      return std::nullopt; // not moving downstream at the last point
    }
    // Line u(s), weighted
    double sw = 0., sws = 0., swu = 0., swss = 0., swsu = 0.;
    for (std::size_t k = 0; k < 3; ++k) {
      if (!(su2[k] > 0.)) {
        return std::nullopt;
      }
      double const wt = 1. / su2[k];
      sw += wt;
      sws += wt * s[k];
      swu += wt * u[k];
      swss += wt * s[k] * s[k];
      swsu += wt * s[k] * u[k];
    }
    double const den = sw * swss - sws * sws;
    if (!(den > 0.)) {
      return std::nullopt;
    }
    double const slope = (sw * swsu - sws * swu) / den;
    double const icept = (swu - slope * sws) / sw;
    line_chi2          = 0.;
    for (std::size_t k = 0; k < 3; ++k) {
      double const r = u[k] - icept - slope * s[k];
      line_chi2 += r * r / su2[k];
    }
    // Direction of motion and position at the last point
    double const norm = std::sqrt(1. + slope * slope);
    std::array<double, 3> d{};
    for (std::size_t i = 0; i < 3; ++i) {
      d[i] = (tw * frame.w[i] + tv * frame.v[i] + slope * frame.b[i]) / norm;
    }
    if (!(d[2] > 0.)) {
      return std::nullopt;
    }
    double const du = icept + slope * s[2] - u[2];
    std::array<double, 3> P3{p3.x + du * frame.b[0], p3.y + du * frame.b[1], p3.z + du * frame.b[2]};
    kf::state st;
    st.z            = z_seed;
    st.direction    = +1;
    st.par[kf::TX]  = d[0] / d[2];
    st.par[kf::TY]  = d[1] / d[2];
    st.par[kf::X]   = P3[0] + st.par[kf::TX] * (z_seed - P3[2]);
    st.par[kf::Y]   = P3[1] + st.par[kf::TY] * (z_seed - P3[2]);
    st.par[kf::T]   = 0.;
    st.par[kf::QOP] = 0.;
    if (!straight) {
      double const p_t = CLHEP::c_light * CLHEP::tesla * frame.field * R;
      double const p   = p_t * norm;
      // The centre is on the side of v x B for a positive charge
      std::array<double, 3> const toc{(cw - w[2]) * frame.w[0] + (cv - v[2]) * frame.v[0],
                                      (cw - w[2]) * frame.w[1] + (cv - v[2]) * frame.v[1],
                                      (cw - w[2]) * frame.w[2] + (cv - v[2]) * frame.v[2]};
      double const side = dot(toc, cross(d, frame.b));
      st.par[kf::QOP]   = (side > 0. ? 1. : -1.) / p;
    }
    return st;
  }

  std::vector<triplet> make_triplets(const std::vector<station_point>& points, std::size_t last,
                                     const std::vector<bool>& used, const bending_frame& frame,
                                     const std::function<double(const std::array<std::size_t, 3>&)>& z_seed,
                                     const triplet_config& cfg) {
    std::vector<triplet> result;
    auto const& p3       = points[last];
    std::size_t const s3 = p3.station;
    auto const vw        = [&](const station_point& p, double& w, double& v) {
      std::array<double, 3> const P{p.x, p.y, p.z};
      w = dot(frame.w, P);
      v = dot(frame.v, P);
    };
    auto const slope_ok = [&](const station_point& a, const station_point& b) {
      double wa, va, wb, vb;
      vw(a, wa, va);
      vw(b, wb, vb);
      return wb > wa && std::abs((vb - va) / (wb - wa)) <= cfg.max_slope;
    };
    // Station pairs (s2, s1), nearest first, at most max_gap stations skipped
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    // A step between two points of the triplet is 1 + the stations it skips
    std::size_t const max_step = 1 + static_cast<std::size_t>(cfg.max_gap);
    for (std::size_t g2 = 1; g2 <= max_step; ++g2) {
      for (std::size_t g1 = 1; g1 <= max_step; ++g1) {
        if (g2 + g1 - 2 > static_cast<std::size_t>(cfg.max_gap) || s3 < g2 + g1) {
          continue;
        }
        pairs.emplace_back(s3 - g2, s3 - g2 - g1);
      }
    }
    std::sort(pairs.begin(), pairs.end(), [&](const auto& a, const auto& b) {
      return std::make_pair(s3 - a.second, s3 - a.first) < std::make_pair(s3 - b.second, s3 - b.first);
    });
    for (auto const& [s2, s1] : pairs) {
      for (std::size_t j = 0; j < points.size(); ++j) {
        if (points[j].station != s2 || used[j] || !slope_ok(points[j], p3)) {
          continue;
        }
        for (std::size_t i = 0; i < points.size(); ++i) {
          if (points[i].station != s1 || used[i] || !slope_ok(points[i], points[j])) {
            continue;
          }
          triplet t;
          t.points = {i, j, last};
          double chi2;
          auto const st = circle_state(points[i], points[j], p3, frame, z_seed(t.points), chi2);
          if (!st || !(chi2 <= cfg.max_line_chi2)) {
            continue;
          }
          t.line_chi2 = chi2;
          t.state     = *st;
          result.push_back(std::move(t));
        }
      }
    }
    return result;
  }

  std::vector<seed> build_triplet_seeds(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                        std::size_t window, const reco::timerange& range,
                                        const sand::geoinfo::tracker_info& tracker, const station_layout& layout,
                                        sand::field_probe& probe, kf::session& kfs, const triplet_settings& s,
                                        build_counters& counters) {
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
    UFW_DEBUG(
        "sand::tracker::seeding::triplets::build_triplet_seeds: window {}: {} hits, {} groups, {} points, {} seeds.",
        window, in.size(), groups.size(), points.size(), output.size());
    return output;
  }

  // The checks of the settings of the triplet seeder, with the helpers of seeding::detail.

  std::optional<std::string> check(const triplet_config& cfg) {
    return detail::first({detail::integer("triplets.max_gap", cfg.max_gap, 0),
                          detail::number("triplets.max_slope", cfg.max_slope, 0., false),
                          detail::number("triplets.max_line_chi2", cfg.max_line_chi2, 0., false)});
  }

  std::optional<std::string> check(const triplet_settings& s) {
    // min_wires: at least one degree of freedom for kalman::seed_quality(), 6 parameters + 1; s_unset_count (0) fails
    return detail::first({seeding::check(s.points), check(s.triplets),
                          detail::number("bending_frame.min_sin", s.bending_min_sin, 0., false, 1.),
                          seeding::check(s.fit),
                          detail::integer("min_wires",
                                          s.min_wires > static_cast<std::size_t>(std::numeric_limits<int>::max())
                                              ? std::numeric_limits<long long>::max()
                                              : static_cast<long long>(s.min_wires),
                                          static_cast<long long>(kf::s_dim) + 1),
                          detail::number("max_chi2_ndf", s.max_chi2_ndf, 0., false),
                          detail::number("min_momentum", s.min_momentum, 0., false),
                          detail::number("window_tolerance", s.window_tolerance, 0., true),
                          detail::number("covariance.sigma_x", s.sigma_x, 0., false),
                          detail::number("covariance.sigma_y", s.sigma_y, 0., false),
                          detail::number("covariance.sigma_tx", s.sigma_tx, 0., false),
                          detail::number("covariance.sigma_ty", s.sigma_ty, 0., false),
                          detail::number("covariance.sigma_qop_relative", s.sigma_qop_relative, 0., false),
                          detail::number("covariance.sigma_qop_min", s.sigma_qop_min, 0., false)});
  }

} // namespace sand::tracker::seeding::triplets
