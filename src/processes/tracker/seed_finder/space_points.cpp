#include "space_points.hpp"

#include <tracker_kalman/wire_axes.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <tuple>
#include <utility>

namespace sand::tracker {

  namespace {

    using kalman::located_hit;

    /// A hit with the position of its wire across the wires of its view: n . (x, y), n the normal of kalman::wire_axes
    struct view_hit {
      const located_hit* hit;
      double coordinate;
    };

    /// Hits on adjacent wires of one view of a station, with a common time
    struct wire_group {
      std::vector<view_hit> hits;
      time_overlap time;
      double nx, ny;     ///< Normal to the wires
      double coordinate; ///< Mean over the wires [mm]
      double sigma;      ///< Error of the coordinate [mm]
      double z;          ///< Mean over the wires [mm]

      const geoinfo::tracker_info::wire_place& place() const { return hits.front().hit->place; }
    };

    using group_set = std::vector<const wire_group*>;

    /// The hits by station, view and position in the view: the same order whatever the order of the input
    std::vector<view_hit> sort_by_position(const std::vector<located_hit>& hits) {
      std::vector<view_hit> sorted;
      for (auto const& hit : hits) {
        auto const axes = kalman::axes_of(*hit.wire);
        sorted.push_back({&hit, axes.nx * hit.wire->head.x() + axes.ny * hit.wire->head.y()});
      }
      auto const key = [](const view_hit& h) {
        return std::make_tuple(h.hit->place.station_index, h.hit->place.view_index, h.coordinate,
                               h.hit->place.wire_index, h.hit->tdc);
      };
      std::sort(sorted.begin(), sorted.end(), [&](const view_hit& a, const view_hit& b) { return key(a) < key(b); });
      return sorted;
    }

    bool same_view(const wire_group& group, const located_hit& hit) {
      return group.place().station_index == hit.place.station_index && group.place().view_index == hit.place.view_index;
    }

    bool can_join(const wire_group& group, const located_hit& hit, double time_tolerance) {
      if (!overlap(group.time, time_overlap(hit.crossing_interval)).exists(time_tolerance)) {
        return false;
      }
      return std::any_of(group.hits.begin(), group.hits.end(), [&](const view_hit& member) {
        return member.hit->wire == hit.wire || member.hit->wire->is_adjacent(hit.wire);
      });
    }

    /// Coordinate, error and z of a group from its wires, each counted once. The particle can be anywhere in the cells:
    /// the error is that of a uniform distribution.
    void measure(wire_group& group) {
      auto const axes   = kalman::axes_of(*group.hits.front().hit->wire);
      group.nx          = axes.nx;
      group.ny          = axes.ny;
      std::size_t wires = 0;
      double sum = 0., sum_z = 0., largest_radius = 0.;
      const geoinfo::tracker_info::wire* previous_wire = nullptr;
      for (auto const& [hit, coordinate] : group.hits) { // the hits of a wire are next to each other
        if (hit->wire == previous_wire) {
          continue;
        }
        previous_wire = hit->wire;
        ++wires;
        sum += coordinate;
        sum_z += hit->wire->z();
        largest_radius = std::max(largest_radius, hit->wire->max_radius);
      }
      double const width = group.hits.back().coordinate - group.hits.front().coordinate + 2. * largest_radius;
      group.coordinate   = sum / wires;
      group.z            = sum_z / wires;
      group.sigma        = width / std::sqrt(12.);
    }

    /// The groups, by station and view
    std::vector<wire_group> make_groups(const std::vector<located_hit>& hits, double time_tolerance) {
      std::vector<wire_group> groups;
      std::size_t first_of_view = 0;
      for (auto const& h : sort_by_position(hits)) {
        if (first_of_view < groups.size() && !same_view(groups[first_of_view], *h.hit)) {
          first_of_view = groups.size();
        }
        auto const group = std::find_if(groups.begin() + first_of_view, groups.end(),
                                        [&](const wire_group& g) { return can_join(g, *h.hit, time_tolerance); });
        auto& joined     = group != groups.end() ? *group : groups.emplace_back();
        joined.hits.push_back(h);
        joined.time = overlap(joined.time, time_overlap(h.hit->crossing_interval));
      }
      std::for_each(groups.begin(), groups.end(), measure);
      return groups;
    }

    time_overlap time_of(const group_set& groups) {
      time_overlap time;
      for (auto const* group : groups) {
        time = overlap(time, group->time);
      }
      return time;
    }

    const located_hit* earliest_hit(const wire_group& group) {
      return std::min_element(group.hits.begin(), group.hits.end(),
                              [](const view_hit& a, const view_hit& b) { return a.hit->tdc < b.hit->tdc; })
          ->hit;
    }

    /// The point closest to the lines n . (x, y) = coordinate of the groups, by least squares. The views of a station
    /// are never parallel, so it always exists.
    space_point crossing_point(const group_set& groups) {
      double a_xx = 0., a_xy = 0., a_yy = 0., b_x = 0., b_y = 0., z = 0.;
      for (auto const* g : groups) {
        double const weight = 1. / (g->sigma * g->sigma);
        a_xx += weight * g->nx * g->nx;
        a_xy += weight * g->nx * g->ny;
        a_yy += weight * g->ny * g->ny;
        b_x += weight * g->nx * g->coordinate;
        b_y += weight * g->ny * g->coordinate;
        z += g->z;
      }
      double const determinant = a_xx * a_yy - a_xy * a_xy;
      space_point point{};
      point.station = groups.front()->place().station_index;
      point.time    = time_of(groups);
      point.position.SetXYZ((a_yy * b_x - a_xy * b_y) / determinant, (a_xx * b_y - a_xy * b_x) / determinant,
                            z / groups.size());
      point.covariance(0, 0) = a_yy / determinant;
      point.covariance(0, 1) = -a_xy / determinant;
      point.covariance(1, 1) = a_xx / determinant;
      for (auto const* g : groups) {
        double const distance = g->nx * point.position.x() + g->ny * point.position.y() - g->coordinate;
        point.chi2 += distance * distance / (g->sigma * g->sigma);
        point.first_hits.push_back(earliest_hit(*g));
      }
      return point;
    }

    /// The pairs of groups of different views with a common time
    std::vector<group_set> pairs_of(const group_set& station, double time_tolerance) {
      std::vector<group_set> pairs;
      for (std::size_t i = 0; i < station.size(); ++i) {
        for (std::size_t j = i + 1; j < station.size(); ++j) {
          group_set const pair{station[i], station[j]};
          if (pair[0]->place().view_index != pair[1]->place().view_index && time_of(pair).exists(time_tolerance)) {
            pairs.push_back(pair);
          }
        }
      }
      return pairs;
    }

    /// The points of one station. Its groups are ordered by view.
    std::vector<space_point> points_of(const group_set& station, double time_tolerance, double max_chi2) {
      std::vector<space_point> points;
      group_set used;
      for (auto const& pair : pairs_of(station, time_tolerance)) {
        for (auto const* third : station) {
          group_set const groups{pair[0], pair[1], third};
          if (third->place().view_index <= pair[1]->place().view_index || !time_of(groups).exists(time_tolerance)) {
            continue;
          }
          auto point = crossing_point(groups);
          if (point.chi2 <= max_chi2) {
            points.push_back(std::move(point));
            used.insert(used.end(), groups.begin(), groups.end());
          }
        }
      }
      group_set left;
      std::copy_if(station.begin(), station.end(), std::back_inserter(left),
                   [&](const wire_group* group) { return std::find(used.begin(), used.end(), group) == used.end(); });
      for (auto const& pair : pairs_of(left, time_tolerance)) {
        points.push_back(crossing_point(pair));
      }
      return points;
    }

  } // namespace

  std::vector<space_point> build_space_points(const std::vector<located_hit>& hits, double time_tolerance,
                                              double max_chi2) {
    auto const groups = make_groups(hits, time_tolerance);
    std::vector<space_point> points;
    for (auto begin = groups.begin(); begin != groups.end();) {
      auto const end = std::find_if(begin, groups.end(), [&](const wire_group& group) {
        return group.place().station_index != begin->place().station_index;
      });
      group_set station;
      std::for_each(begin, end, [&](const wire_group& group) { station.push_back(&group); });
      for (auto& point : points_of(station, time_tolerance, max_chi2)) {
        points.push_back(std::move(point));
      }
      begin = end;
    }
    return points;
  }

} // namespace sand::tracker
