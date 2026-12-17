#include "seeding_utilities.hpp"

#include <kalman/track_conversion.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace sand::tracker::seeding {

  namespace kf = sand::tracker::kalman;

  namespace {

    /// Root of the set of i, with path halving
    std::size_t find_root(std::vector<std::size_t>& parent, std::size_t i) {
      while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i         = parent[i];
      }
      return i;
    }

    /// Normal n = (-u_y, u_x) to a wire and its coordinate n . W0
    void wire_coordinate(const kf::wire_geometry& w, double& nx, double& ny, double& c) {
      double ux, uy;
      w.along(ux, uy);
      nx = -uy;
      ny = ux;
      c  = nx * w.head()[0] + ny * w.head()[1];
    }

    double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
      return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    std::array<double, 3> cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {
      return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    /// Least-squares point of a set of groups; false if the normal matrix is singular
    bool solve_point(const std::vector<wire_group>& groups, const std::vector<std::size_t>& set, station_point& p) {
      double a00 = 0., a01 = 0., a11 = 0., b0 = 0., b1 = 0., z = 0.;
      for (auto k : set) {
        auto const& g  = groups[k];
        double const w = 1. / (g.sigma * g.sigma);
        a00 += w * g.nx * g.nx;
        a01 += w * g.nx * g.ny;
        a11 += w * g.ny * g.ny;
        b0 += w * g.nx * g.coordinate;
        b1 += w * g.ny * g.coordinate;
        z += g.z;
      }
      double const det = a00 * a11 - a01 * a01;
      if (!(det > 0.) || !std::isfinite(det)) {
        return false;
      }
      p.x    = (a11 * b0 - a01 * b1) / det;
      p.y    = (a00 * b1 - a01 * b0) / det;
      p.z    = z / static_cast<double>(set.size());
      p.cov  = {a11 / det, -a01 / det, a00 / det};
      p.chi2 = 0.;
      for (auto k : set) {
        auto const& g  = groups[k];
        double const r = (g.nx * p.x + g.ny * p.y - g.coordinate) / g.sigma;
        p.chi2 += r * r;
      }
      p.groups  = set;
      p.station = groups[set.front()].station;
      return true;
    }

  } // namespace

  std::vector<wire_group> make_groups(const std::vector<seed_hit>& hits,
                                      const std::function<bool(std::size_t, std::size_t)>& adjacent) {
    std::size_t const n = hits.size();
    std::vector<double> nx(n), ny(n), c(n);
    for (std::size_t i = 0; i < n; ++i) {
      wire_coordinate(hits[i].wire, nx[i], ny[i], c[i]);
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return std::tie(hits[a].station, hits[a].view, c[a], a) < std::tie(hits[b].station, hits[b].view, c[b], b);
    });
    std::vector<std::size_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    // Blocks of one station and view, contiguous in order
    for (std::size_t begin = 0; begin < n;) {
      std::size_t end = begin + 1;
      while (end < n && hits[order[end]].station == hits[order[begin]].station
             && hits[order[end]].view == hits[order[begin]].view) {
        ++end;
      }
      for (std::size_t i = begin; i < end; ++i) {
        for (std::size_t j = i + 1; j < end; ++j) {
          auto const a = order[i];
          auto const b = order[j];
          if (hits[a].wire_id == hits[b].wire_id || adjacent(a, b)) {
            auto const ra = find_root(parent, a);
            auto const rb = find_root(parent, b);
            if (ra != rb) {
              parent[std::max(ra, rb)] = std::min(ra, rb);
            }
          }
        }
      }
      begin = end;
    }
    // Members of each set, in increasing position
    std::vector<std::vector<std::size_t>> sets(n);
    for (std::size_t i = 0; i < n; ++i) {
      sets[find_root(parent, i)].push_back(i);
    }
    std::vector<wire_group> groups;
    for (std::size_t r = 0; r < n; ++r) {
      if (sets[r].empty()) {
        continue;
      }
      wire_group g;
      g.station = hits[r].station;
      g.view    = hits[r].view;
      g.members = sets[r];
      // Distinct wires: the first hit of each wire identifier
      std::vector<std::size_t> wires;
      for (auto m : g.members) {
        if (std::none_of(wires.begin(), wires.end(),
                         [&](std::size_t k) { return hits[k].wire_id == hits[m].wire_id; })) {
          wires.push_back(m);
        }
      }
      // Sums in the order of the coordinates, so that they do not depend on the order of the input
      std::sort(wires.begin(), wires.end(), [&](std::size_t a, std::size_t b) {
        return std::tie(c[a], hits[a].wire_id) < std::tie(c[b], hits[b].wire_id);
      });
      g.nx       = nx[wires.front()];
      g.ny       = ny[wires.front()];
      double sum = 0., zsum = 0., lo = c[wires.front()], hi = lo, rmax = 0.;
      for (auto k : wires) {
        sum += c[k];
        zsum += hits[k].wire.z();
        lo   = std::min(lo, c[k]);
        hi   = std::max(hi, c[k]);
        rmax = std::max(rmax, hits[k].max_radius);
      }
      g.coordinate = sum / static_cast<double>(wires.size());
      g.z          = zsum / static_cast<double>(wires.size());
      g.sigma      = (hi - lo + 2. * rmax) / std::sqrt(12.); // standard deviation of a uniform distribution
      groups.push_back(std::move(g));
    }
    std::sort(groups.begin(), groups.end(), [](const wire_group& a, const wire_group& b) {
      return std::tie(a.station, a.view, a.coordinate, a.members.front())
           < std::tie(b.station, b.view, b.coordinate, b.members.front());
    });
    return groups;
  }

  std::vector<station_point> make_station_points(const std::vector<wire_group>& groups, const point_config& cfg) {
    std::vector<station_point> points;
    if (groups.empty()) {
      return points;
    }
    for (auto const& g : groups) {
      if (g.station != groups.front().station) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::seeding::make_station_points: the groups are of stations {} and {}, "
                               "they must be of one station",
                               groups.front().station, g.station));
      }
    }
    // Groups of each view, views in increasing order
    std::vector<std::size_t> views;
    for (auto const& g : groups) {
      if (std::find(views.begin(), views.end(), g.view) == views.end()) {
        views.push_back(g.view);
      }
    }
    std::sort(views.begin(), views.end());
    std::vector<std::vector<std::size_t>> of_view(views.size());
    for (std::size_t k = 0; k < groups.size(); ++k) {
      auto const v = std::find(views.begin(), views.end(), groups[k].view) - views.begin();
      of_view[v].push_back(k);
    }
    auto const crossing = [&](std::size_t a, std::size_t b) {
      return std::abs(groups[a].nx * groups[b].ny - groups[a].ny * groups[b].nx) >= cfg.min_crossing;
    };
    std::vector<bool> used(groups.size(), false);
    // Three views
    for (std::size_t va = 0; va < views.size(); ++va) {
      for (std::size_t vb = va + 1; vb < views.size(); ++vb) {
        for (std::size_t vc = vb + 1; vc < views.size(); ++vc) {
          for (auto a : of_view[va]) {
            for (auto b : of_view[vb]) {
              for (auto c : of_view[vc]) {
                if (!crossing(a, b) && !crossing(a, c) && !crossing(b, c)) {
                  continue;
                }
                station_point p;
                if (solve_point(groups, {a, b, c}, p) && p.chi2 <= cfg.max_chi2) {
                  used[a] = used[b] = used[c] = true;
                  points.push_back(std::move(p));
                }
              }
            }
          }
        }
      }
    }
    // Two views, of groups in no point of three views
    for (std::size_t va = 0; va < views.size(); ++va) {
      for (std::size_t vb = va + 1; vb < views.size(); ++vb) {
        for (auto a : of_view[va]) {
          for (auto b : of_view[vb]) {
            if (used[a] || used[b] || !crossing(a, b)) {
              continue;
            }
            station_point p;
            if (solve_point(groups, {a, b}, p)) {
              points.push_back(std::move(p));
            }
          }
        }
      }
    }
    return points;
  }

  bending_frame make_bending_frame(const std::array<double, 3>& field, double min_sin) {
    double const mag = std::sqrt(dot(field, field));
    if (!(mag > 0.) || !std::isfinite(mag)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::seeding::make_bending_frame: the field ({}, {}, {}) T has no direction",
                             field[0], field[1], field[2]));
    }
    bending_frame f;
    f.field          = mag;
    f.b              = {field[0] / mag, field[1] / mag, field[2] / mag};
    double const sin = std::hypot(f.b[0], f.b[1]);
    if (!(sin >= min_sin)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::seeding::make_bending_frame: the field ({}, {}, {}) T is too close to z "
                             "(sine of the angle {}, at least {} needed): the stations do not measure its curvature",
                             field[0], field[1], field[2], sin, min_sin));
    }
    std::array<double, 3> w{-f.b[2] * f.b[0], -f.b[2] * f.b[1], 1. - f.b[2] * f.b[2]};
    double const wn = std::sqrt(dot(w, w));
    f.w             = {w[0] / wn, w[1] / wn, w[2] / wn};
    f.v             = cross(f.b, f.w);
    return f;
  }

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

  bool time_in_window(double t, double earliest, double latest, double tolerance) {
    return t >= earliest - tolerance && t < latest + tolerance;
  }

  namespace {

    /// Predictions of the wires for a state of the seed plane
    struct evaluation {
      std::vector<double> residuals; ///< TDC - prediction [ns]
      std::vector<kf::row_t> H;      ///< Derivatives of the predictions with respect to the state of the seed plane
      std::vector<int> sides;        ///< Sign of the distance of closest approach
    };

    std::optional<evaluation> evaluate(const kf::state& s, const std::vector<seed_hit>& wires, kf::session& kfs) {
      auto const& cal = kfs.calibration();
      evaluation e;
      e.residuals.reserve(wires.size());
      e.H.reserve(wires.size());
      e.sides.reserve(wires.size());
      for (auto const& h : wires) {
        auto const res = kfs.propagate_in_field(s, h.wire.z(), kf::s_seed_time_hypothesis);
        if (!res) {
          return std::nullopt;
        }
        auto const plus  = kf::wire_time(res->out, h.wire, +1, cal);
        auto const minus = kf::wire_time(res->out, h.wire, -1, cal);
        // plus - minus = 2 d / v_d: the side is the sign of d
        int const side   = plus.value >= minus.value ? +1 : -1;
        auto const& pred = side > 0 ? plus : minus;
        e.residuals.push_back(h.tdc - pred.value);
        e.H.push_back(pred.H * res->F);
        e.sides.push_back(side);
      }
      return e;
    }

  } // namespace

  namespace {

    /// One Gauss-Newton fit from the state start, with the prior centred on initial
    fit_result fit_from(const kf::state& initial, const kf::state& start, const std::vector<seed_hit>& wires,
                        kf::session& kfs, const fit_config& cfg) {
      fit_result r;
      if (wires.empty()) {
        r.reason = "no wires";
        return r;
      }
      double const var = kfs.calibration().time_resolution * kfs.calibration().time_resolution;
      kf::state p      = start;
      p.cov            = kf::sym_matrix_t();
      p.par[kf::T]     = 0.;
      // First time: median of the times of the wires with the initial state
      auto e = evaluate(p, wires, kfs);
      if (!e) {
        r.reason = "propagation failed";
        return r;
      }
      {
        std::vector<double> t = e->residuals;
        std::sort(t.begin(), t.end());
        std::size_t const m = t.size() / 2;
        p.par[kf::T]        = t.size() % 2 ? t[m] : 0.5 * (t[m - 1] + t[m]);
        for (auto& x : e->residuals) {
          x -= p.par[kf::T];
        }
      }
      kf::vector_t prior_inv;
      prior_inv[kf::X] = prior_inv[kf::Y] = 1. / (cfg.prior_position * cfg.prior_position);
      prior_inv[kf::TX] = prior_inv[kf::TY] = 1. / (cfg.prior_slope * cfg.prior_slope);
      prior_inv[kf::QOP]                    = 1. / (cfg.prior_qop * cfg.prior_qop);
      prior_inv[kf::T]                      = 0.;
      // Normal matrix and gradient of the chi2 (with the prior) at the state p
      auto const normal = [&](const evaluation& ev, kf::sym_matrix_t& N, kf::vector_t& g) {
        N = kf::sym_matrix_t();
        g = kf::vector_t();
        for (unsigned k = 0; k < kf::s_dim; ++k) {
          N(k, k) = prior_inv[k];
          g[k]    = prior_inv[k] * (initial.par[k] - p.par[k]);
        }
        for (std::size_t i = 0; i < wires.size(); ++i) {
          auto const& H = ev.H[i];
          for (unsigned a = 0; a < kf::s_dim; ++a) {
            g[a] += H[a] * ev.residuals[i] / var;
            for (unsigned b = 0; b <= a; ++b) {
              N(a, b) += H[a] * H[b] / var;
            }
          }
        }
      };
      kf::sym_matrix_t cov;
      kf::vector_t g;
      for (int it = 1; it <= cfg.max_iterations; ++it) {
        normal(*e, cov, g);
        if (!cov.Invert()) {
          r.reason = "singular normal matrix";
          return r;
        }
        kf::vector_t const delta = cov * g;
        p.par += delta;
        e = evaluate(p, wires, kfs);
        if (!e) {
          r.reason = "propagation failed";
          return r;
        }
        r.iterations = it;
        if (std::abs(delta[kf::T]) < cfg.convergence) {
          r.ok = true;
          break;
        }
      }
      if (!r.ok) {
        r.reason = "not converged";
        return r;
      }
      normal(*e, cov, g);
      if (!cov.Invert()) {
        r.ok     = false;
        r.reason = "singular normal matrix";
        return r;
      }
      r.state     = p;
      r.state.cov = cov;
      r.chi2      = 0.;
      r.sides     = e->sides;
      for (auto x : e->residuals) {
        r.chi2 += x * x / var;
      }
      r.ndf = static_cast<int>(wires.size()) - static_cast<int>(kf::s_dim);
      return r;
    }

  } // namespace

  fit_result fit_seed(const kf::state& initial, const std::vector<seed_hit>& wires, kf::session& kfs,
                      const fit_config& cfg, const std::array<double, 2>& shift) {
    std::vector<fit_result> fits;
    std::string reason;
    for (double off : cfg.start_offsets) {
      kf::state start = initial;
      start.par[kf::X] += off * shift[0];
      start.par[kf::Y] += off * shift[1];
      auto f = fit_from(initial, start, wires, kfs, cfg);
      if (f.ok) {
        fits.push_back(std::move(f));
      } else if (reason.empty()) {
        reason = f.reason;
      }
    }
    if (fits.empty()) {
      fit_result r;
      r.reason = reason;
      return r;
    }
    // The smallest chi2, the first start among equals
    std::size_t best = 0;
    for (std::size_t k = 1; k < fits.size(); ++k) {
      if (fits[k].chi2 < fits[best].chi2) {
        best = k;
      }
    }
    fit_result r = std::move(fits[best]);
    r.converged  = static_cast<int>(fits.size());
    r.ambiguity  = 0.;
    for (std::size_t k = 0; k < fits.size(); ++k) {
      if (k != best && fits[k].chi2 <= r.chi2 + cfg.ambiguity_chi2) {
        r.ambiguity = std::max(r.ambiguity, std::abs(fits[k].state.par[kf::T] - r.state.par[kf::T]));
      }
    }
    return r;
  }

  // The checks of the settings. Each names the key of the configuration of sand::tracker::seeding::seed_builder, so
  // that the builder can report it as it is.

  namespace detail {

    std::optional<std::string> number(std::string_view key, double v, double lower, bool inclusive, double upper) {
      bool const above = inclusive ? v >= lower : v > lower;
      if (std::isfinite(v) && above && v <= upper) {
        return std::nullopt;
      }
      return fmt::format("'{}' must be a finite number {} {}{}, got {}.", key, inclusive ? ">=" : ">", lower,
                         std::isfinite(upper) ? fmt::format(" and <= {}", upper) : std::string{}, v);
    }

    std::optional<std::string> integer(std::string_view key, long long v, long long lower, long long upper) {
      if (v >= lower && v <= upper) {
        return std::nullopt;
      }
      return fmt::format("'{}' must be an integer in [{}, {}], got {}.", key, lower, upper, v);
    }

    std::optional<std::string> first(std::initializer_list<std::optional<std::string>> problems) {
      for (auto const& p : problems) {
        if (p) {
          return p;
        }
      }
      return std::nullopt;
    }

  } // namespace detail

  std::optional<std::string> check(const point_config& cfg) {
    return detail::first({detail::number("points.max_chi2", cfg.max_chi2, 0., false),
                          detail::number("points.min_crossing", cfg.min_crossing, 0., false, 1.)});
  }

  std::optional<std::string> check(const fit_config& cfg) {
    if (auto p = detail::first({detail::integer("fit.max_iterations", cfg.max_iterations, 1),
                                detail::number("fit.convergence", cfg.convergence, 0., false),
                                detail::number("fit.prior_position", cfg.prior_position, 0., false),
                                detail::number("fit.prior_slope", cfg.prior_slope, 0., false),
                                detail::number("fit.prior_qop", cfg.prior_qop, 0., false)})) {
      return p;
    }
    // Empty: not set
    if (cfg.start_offsets.empty()) {
      return std::string("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got [].");
    }
    for (double x : cfg.start_offsets) {
      if (!std::isfinite(x)) {
        return fmt::format("'fit.start_offsets' must be a nonempty array of finite numbers [mm], got {}.", x);
      }
    }
    return detail::number("fit.ambiguity_chi2", cfg.ambiguity_chi2, 0., true);
  }

} // namespace sand::tracker::seeding
