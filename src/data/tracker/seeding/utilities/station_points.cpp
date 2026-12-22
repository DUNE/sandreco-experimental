#include "station_points.hpp"

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>

namespace sand::tracker::seeding {

  namespace su = sand::utils;

  namespace {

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
      p.position.SetXYZ((a11 * b0 - a01 * b1) / det, (a00 * b1 - a01 * b0) / det, z / static_cast<double>(set.size()));
      p.cov(0, 0) = a11 / det;
      p.cov(0, 1) = -a01 / det;
      p.cov(1, 1) = a00 / det;
      p.chi2      = 0.;
      for (auto k : set) {
        auto const& g  = groups[k];
        double const r = (g.nx * p.position.x() + g.ny * p.position.y() - g.coordinate) / g.sigma;
        p.chi2 += r * r;
      }
      p.groups  = set;
      p.station = groups[set.front()].station;
      return true;
    }

  } // namespace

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

  // The checks of the settings. Each names the key of the configuration of sand::tracker::seeding::seed_builder, so
  // that the builder can report it as it is.

  std::optional<std::string> check(const point_config& cfg) {
    return su::first({su::number("points.max_chi2", cfg.max_chi2, 0., false),
                      su::number("points.min_crossing", cfg.min_crossing, 0., false, 1.)});
  }

} // namespace sand::tracker::seeding
