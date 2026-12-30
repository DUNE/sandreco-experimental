#include "space_points.hpp"

#include <tracker_kalman/wire_axes.hpp>

#include <algorithm>
#include <cmath>
#include <tuple>

namespace sand::tracker {

  namespace {

    using kalman::located_hit;

    /// A hit with the position of its wire in its view, across the wires
    struct view_hit {
      const located_hit* hit;
      double coordinate; ///< n . (x, y) of the wire, with n its normal in kalman::wire_axes [mm]
    };

    /// Hits on adjacent wires of one view, whose times overlap
    struct wire_group {
      std::vector<view_hit> hits;
      time_overlap time;
      double nx, ny;     ///< Normal to the wires
      double coordinate; ///< Mean of the wires [mm]
      double sigma;      ///< Error of the coordinate [mm]
      double z;          ///< Mean of the wires [mm]

      std::size_t view() const { return hits.front().hit->place.view_index; }
    };

    // The steps of build_space_points(), defined below in this order

    /// The hits of each station with hits, ordered by view and by position in the view
    std::vector<std::vector<view_hit>> hits_by_station(const std::vector<located_hit>& hits);

    /// The groups of a station, ordered by view
    std::vector<wire_group> group_adjacent_wires(const std::vector<view_hit>& station_hits, double time_tolerance);

    /// The points where a group of each view cross
    std::vector<space_point> points_of_three_views(const std::vector<wire_group>& groups, double time_tolerance,
                                                   double max_chi2);

    std::vector<wire_group> groups_in_no_point(const std::vector<wire_group>& groups,
                                               const std::vector<space_point>& points);

    /// The points where two groups of different views cross: a view can miss the signal of a particle
    std::vector<space_point> points_of_two_views(const std::vector<wire_group>& groups, double time_tolerance);

    void append(std::vector<space_point>& points, const std::vector<space_point>& others) {
      points.insert(points.end(), others.begin(), others.end());
    }

  } // namespace

  std::vector<space_point> build_space_points(const std::vector<located_hit>& hits, double time_tolerance,
                                              double max_chi2) {
    std::vector<space_point> points;
    for (auto const& station_hits : hits_by_station(hits)) {
      auto const groups      = group_adjacent_wires(station_hits, time_tolerance);
      auto const three_views = points_of_three_views(groups, time_tolerance, max_chi2);
      auto const two_views   = points_of_two_views(groups_in_no_point(groups, three_views), time_tolerance);
      append(points, three_views);
      append(points, two_views);
    }
    return points;
  }

  namespace {

    // ---- hits_by_station()

    auto sorting_key(const view_hit& h) {
      return std::make_tuple(h.hit->place.station_index, h.hit->place.view_index,
                             h.coordinate,            // neighbouring wires next to each other
                             h.hit->place.wire_index, // the hits of one wire together, if two wires are aligned
                             h.hit->tdc);             // the same order whatever the order of the input
    }

    bool comes_before(const view_hit& a, const view_hit& b) { return sorting_key(a) < sorting_key(b); }

    std::vector<std::vector<view_hit>> hits_by_station(const std::vector<located_hit>& hits) {
      std::vector<view_hit> sorted;
      for (auto const& hit : hits) {
        auto const axes = kalman::axes_of(*hit.wire);
        sorted.push_back({&hit, axes.nx * hit.wire->head.x() + axes.ny * hit.wire->head.y()});
      }
      std::sort(sorted.begin(), sorted.end(), comes_before);
      std::vector<std::vector<view_hit>> stations;
      for (auto const& h : sorted) {
        if (stations.empty() || stations.back().back().hit->place.station_index != h.hit->place.station_index) {
          stations.emplace_back();
        }
        stations.back().push_back(h);
      }
      return stations;
    }

    // ---- group_adjacent_wires()

    bool is_on_or_next_to_a_wire_of(const wire_group& group, const located_hit& hit) {
      for (auto const& member : group.hits) {
        if (member.hit->wire == hit.wire || member.hit->wire->is_adjacent(hit.wire)) {
          return true;
        }
      }
      return false;
    }

    bool can_join(const located_hit& hit, const wire_group& group, double time_tolerance) {
      return hit.place.view_index == group.view()
          && overlap(group.time, time_overlap(hit.crossing_interval)).exists(time_tolerance)
          && is_on_or_next_to_a_wire_of(group, hit);
    }

    /// The first group that the hit can join, or a new one
    wire_group& group_for(const located_hit& hit, std::vector<wire_group>& groups, double time_tolerance) {
      for (auto& group : groups) {
        if (can_join(hit, group, time_tolerance)) {
          return group;
        }
      }
      return groups.emplace_back();
    }

    /// One hit for each wire of the group: the hits of a wire are next to each other
    std::vector<view_hit> one_hit_per_wire(const wire_group& group) {
      std::vector<view_hit> wires;
      for (auto const& h : group.hits) {
        if (wires.empty() || wires.back().hit->wire != h.hit->wire) {
          wires.push_back(h);
        }
      }
      return wires;
    }

    void calculate_position_and_error(wire_group& group) {
      auto const wires      = one_hit_per_wire(group);
      double sum_coordinate = 0., sum_z = 0., largest_radius = 0.;
      for (auto const& [hit, coordinate] : wires) {
        sum_coordinate += coordinate;
        sum_z += hit->wire->z();
        largest_radius = std::max(largest_radius, hit->wire->max_radius);
      }
      group.coordinate = sum_coordinate / wires.size();
      group.z          = sum_z / wires.size();
      // The particle can be anywhere in the cells of the wires: the error is that of a uniform distribution
      double const width = wires.back().coordinate - wires.front().coordinate + 2. * largest_radius;
      group.sigma        = width / std::sqrt(12.);
      auto const axes    = kalman::axes_of(*wires.front().hit->wire);
      group.nx           = axes.nx;
      group.ny           = axes.ny;
    }

    std::vector<wire_group> group_adjacent_wires(const std::vector<view_hit>& station_hits, double time_tolerance) {
      std::vector<wire_group> groups;
      for (auto const& h : station_hits) {
        auto& group = group_for(*h.hit, groups, time_tolerance);
        group.hits.push_back(h);
        group.time = overlap(group.time, time_overlap(h.hit->crossing_interval));
      }
      for (auto& group : groups) {
        calculate_position_and_error(group);
      }
      return groups;
    }

    // ---- points_of_three_views()

    std::vector<const wire_group*> groups_of_view(std::size_t view, const std::vector<wire_group>& groups) {
      std::vector<const wire_group*> of_view;
      for (auto const& group : groups) {
        if (group.view() == view) {
          of_view.push_back(&group);
        }
      }
      return of_view;
    }

    const located_hit* earliest_hit(const wire_group& group) {
      auto const* earliest = group.hits.front().hit;
      for (auto const& h : group.hits) {
        if (h.hit->tdc < earliest->tdc) {
          earliest = h.hit;
        }
      }
      return earliest;
    }

    /// Set x, y and their covariance: the point closest to the lines n . (x, y) = coordinate of the groups, by weighted
    /// least squares. The views of a station are never parallel, so it always exists.
    void cross_lines(space_point& point, const std::vector<const wire_group*>& groups) {
      double a_xx = 0., a_xy = 0., a_yy = 0., b_x = 0., b_y = 0.; // normal equations: a (x, y) = b
      for (auto const* group : groups) {
        double const weight = 1. / (group->sigma * group->sigma);
        a_xx += weight * group->nx * group->nx;
        a_xy += weight * group->nx * group->ny;
        a_yy += weight * group->ny * group->ny;
        b_x += weight * group->nx * group->coordinate;
        b_y += weight * group->ny * group->coordinate;
      }
      double const determinant = a_xx * a_yy - a_xy * a_xy;
      point.position.SetX((a_yy * b_x - a_xy * b_y) / determinant);
      point.position.SetY((a_xx * b_y - a_xy * b_x) / determinant);
      point.covariance(0, 0) = a_yy / determinant;
      point.covariance(0, 1) = -a_xy / determinant;
      point.covariance(1, 1) = a_xx / determinant;
    }

    space_point crossing_point(const std::vector<const wire_group*>& groups) {
      space_point point{};
      point.station = groups.front()->hits.front().hit->place.station_index;
      cross_lines(point, groups);
      double sum_z = 0.;
      for (auto const* group : groups) {
        double const distance = group->nx * point.position.x() + group->ny * point.position.y() - group->coordinate;
        point.chi2 += distance * distance / (group->sigma * group->sigma);
        point.time = overlap(point.time, group->time);
        point.first_hits.push_back(earliest_hit(*group));
        sum_z += group->z;
      }
      point.position.SetZ(sum_z / groups.size());
      return point;
    }

    std::vector<space_point> points_of_three_views(const std::vector<wire_group>& groups, double time_tolerance,
                                                   double max_chi2) {
      auto const first_view  = groups_of_view(0, groups);
      auto const second_view = groups_of_view(1, groups);
      auto const third_view  = groups_of_view(2, groups);
      std::vector<space_point> points;
      for (auto const* first : first_view) {
        for (auto const* second : second_view) {
          for (auto const* third : third_view) {
            if (!overlap(overlap(first->time, second->time), third->time).exists(time_tolerance)) {
              continue;
            }
            auto const point = crossing_point({first, second, third});
            if (point.chi2 <= max_chi2) {
              points.push_back(point);
            }
          }
        }
      }
      return points;
    }

    // ---- groups_in_no_point()

    /// A hit is in one group only, so the earliest hit of the group is enough to find it
    bool is_in_a_point(const wire_group& group, const std::vector<space_point>& points) {
      auto const* hit_of_group = earliest_hit(group);
      for (auto const& point : points) {
        for (auto const* hit : point.first_hits) {
          if (hit == hit_of_group) {
            return true;
          }
        }
      }
      return false;
    }

    std::vector<wire_group> groups_in_no_point(const std::vector<wire_group>& groups,
                                               const std::vector<space_point>& points) {
      std::vector<wire_group> in_no_point;
      for (auto const& group : groups) {
        if (!is_in_a_point(group, points)) {
          in_no_point.push_back(group);
        }
      }
      return in_no_point;
    }

    // ---- points_of_two_views()

    std::vector<space_point> points_of_two_views(const std::vector<wire_group>& groups, double time_tolerance) {
      std::vector<space_point> points;
      for (auto const& first : groups) {
        for (auto const& second : groups) {
          if (first.view() < second.view() && overlap(first.time, second.time).exists(time_tolerance)) {
            points.push_back(crossing_point({&first, &second}));
          }
        }
      }
      return points;
    }

  } // namespace

} // namespace sand::tracker
