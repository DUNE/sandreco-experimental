#include "wire_groups.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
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

    /// Normal n to a wire and its coordinate n . W0
    void wire_coordinate(const kf::wire_geometry& w, double& nx, double& ny, double& c) {
      w.normal(nx, ny);
      c = nx * w.head().x() + ny * w.head().y();
    }

  } // namespace

  std::vector<wire_group> make_groups(const std::vector<kf::located_hit>& hits,
                                      const std::function<bool(std::size_t, std::size_t)>& adjacent) {
    std::size_t const n = hits.size();
    std::vector<double> nx(n), ny(n), c(n);
    for (std::size_t i = 0; i < n; ++i) {
      wire_coordinate(hits[i].wire, nx[i], ny[i], c[i]);
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return std::tie(hits[a].place.station_index, hits[a].place.view_index, c[a], a)
           < std::tie(hits[b].place.station_index, hits[b].place.view_index, c[b], b);
    });
    std::vector<std::size_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    // Blocks of one station and view, contiguous in order
    for (std::size_t begin = 0; begin < n;) {
      std::size_t end = begin + 1;
      while (end < n && hits[order[end]].place.station_index == hits[order[begin]].place.station_index
             && hits[order[end]].place.view_index == hits[order[begin]].place.view_index) {
        ++end;
      }
      for (std::size_t i = begin; i < end; ++i) {
        for (std::size_t j = i + 1; j < end; ++j) {
          auto const a = order[i];
          auto const b = order[j];
          if (hits[a].place.wire_index == hits[b].place.wire_index || adjacent(a, b)) {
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
      g.station = hits[r].place.station_index;
      g.view    = hits[r].place.view_index;
      g.members = sets[r];
      // Distinct wires: the first hit of each wire identifier
      std::vector<std::size_t> wires;
      for (auto m : g.members) {
        if (std::none_of(wires.begin(), wires.end(),
                         [&](std::size_t k) { return hits[k].place.wire_index == hits[m].place.wire_index; })) {
          wires.push_back(m);
        }
      }
      // Sums in the order of the coordinates, so that they do not depend on the order of the input
      std::sort(wires.begin(), wires.end(), [&](std::size_t a, std::size_t b) {
        return std::tie(c[a], hits[a].place.wire_index) < std::tie(c[b], hits[b].place.wire_index);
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

} // namespace sand::tracker::seeding
