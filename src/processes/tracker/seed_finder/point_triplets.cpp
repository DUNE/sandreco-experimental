#include "point_triplets.hpp"

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace sand::tracker {

  namespace {

    /// The points of every station, by the position of the station along z
    using station_points = std::vector<std::vector<const space_point*>>;

    /// A unit vector in the plane of the wires
    struct plane_axis {
      double x, y;

      double coordinate(const space_point& p) const { return x * p.position.x() + y * p.position.y(); }
      double variance(const space_point& p) const {
        return x * x * p.covariance(0, 0) + 2. * x * y * p.covariance(0, 1) + y * y * p.covariance(1, 1);
      }
    };

    /// The directions of the plane of the wires along the field and across it
    struct field_axes {
      plane_axis along;
      plane_axis across;
    };

    // The steps of join_points(), defined below in this order

    station_points points_by_station(const std::vector<space_point>& points);

    /// The points that can be the middle one, in the nearest station upstream of the last point that has any
    std::vector<const space_point*> middle_points(const space_point& last, const station_points& stations,
                                                  const magnetic_field& field, const triplet_settings& settings);

    /// The points that can be the first one, in the nearest station upstream of the middle point that has any
    std::vector<const space_point*> first_points(const space_point& middle, const space_point& last,
                                                 const station_points& stations, const field_axes& axes,
                                                 const triplet_settings& settings);

    /// The axes of the field at a point. A track bends across the field and not along it.
    field_axes field_axes_at(const pos_3d& position, const magnetic_field& field);

    /// The state, at the last point, of the straight line closest to the three points
    state line_through(const space_point& first, const space_point& middle, const space_point& last,
                       const field_axes& axes);

  } // namespace

  std::vector<point_triplet> join_points(const std::vector<space_point>& points, const magnetic_field& field,
                                         const triplet_settings& settings) {
    auto const stations = points_by_station(points);
    std::vector<point_triplet> triplets;
    for (auto const& last : points) {
      for (auto const* middle : middle_points(last, stations, field, settings)) {
        auto const axes = field_axes_at(middle->position, field);
        for (auto const* first : first_points(*middle, last, stations, axes, settings)) {
          triplets.push_back({{first, middle, &last}, line_through(*first, *middle, last, axes)});
        }
      }
    }
    return triplets;
  }

  namespace {

    // ---- points_by_station()

    station_points points_by_station(const std::vector<space_point>& points) {
      station_points stations;
      for (auto const& point : points) {
        stations.resize(point.station + 1); // the points are ordered by station
        stations[point.station].push_back(&point);
      }
      return stations;
    }

    // ---- middle_points()

    double slope(const space_point& upstream, const space_point& downstream, const plane_axis& axis) {
      return (axis.coordinate(downstream) - axis.coordinate(upstream))
           / (downstream.position.z() - upstream.position.z());
    }

    bool can_be_middle(const space_point& middle, const space_point& last, const magnetic_field& field,
                       const triplet_settings& settings) {
      return overlap(middle.time, last.time).exists(settings.time_tolerance)
          && std::abs(slope(middle, last, field_axes_at(middle.position, field).across)) <= settings.max_slope;
    }

    std::vector<const space_point*> middle_points(const space_point& last, const station_points& stations,
                                                  const magnetic_field& field, const triplet_settings& settings) {
      int const nearest  = static_cast<int>(last.station) - 1;
      int const furthest = std::max(0, nearest - settings.max_gap);
      for (int station = nearest; station >= furthest; --station) {
        std::vector<const space_point*> good;
        for (auto const* point : stations[station]) {
          if (can_be_middle(*point, last, field, settings)) {
            good.push_back(point);
          }
        }
        if (!good.empty()) {
          return good;
        }
      }
      return {};
    }

    // ---- first_points()

    struct fitted_line {
      double coordinate; ///< At the last point [mm]
      double slope;
      double chi2;
    };

    /// The straight line in z closest to three points, by weighted least squares, for their coordinate on one axis
    fitted_line fit_line(const std::array<const space_point*, 3>& points, const plane_axis& axis) {
      double sum_w = 0., sum_wz = 0., sum_wu = 0., sum_wzz = 0., sum_wzu = 0.; // w weight, u coordinate
      double const z_last = points.back()->position.z();
      for (auto const* point : points) {
        double const w = 1. / axis.variance(*point);
        double const z = point->position.z() - z_last;
        double const u = axis.coordinate(*point);
        sum_w += w;
        sum_wz += w * z;
        sum_wu += w * u;
        sum_wzz += w * z * z;
        sum_wzu += w * z * u;
      }
      fitted_line line{};
      line.slope      = (sum_w * sum_wzu - sum_wz * sum_wu) / (sum_w * sum_wzz - sum_wz * sum_wz);
      line.coordinate = (sum_wu - line.slope * sum_wz) / sum_w;
      for (auto const* point : points) {
        double const distance = axis.coordinate(*point) - line.coordinate - line.slope * (point->position.z() - z_last);
        line.chi2 += distance * distance / axis.variance(*point);
      }
      return line;
    }

    bool can_be_first(const space_point& first, const space_point& middle, const space_point& last,
                      const field_axes& axes, const triplet_settings& settings) {
      return overlap(overlap(first.time, middle.time), last.time).exists(settings.time_tolerance)
          && std::abs(slope(first, middle, axes.across)) <= settings.max_slope
          && fit_line({&first, &middle, &last}, axes.along).chi2 <= settings.max_line_chi2;
    }

    std::vector<const space_point*> first_points(const space_point& middle, const space_point& last,
                                                 const station_points& stations, const field_axes& axes,
                                                 const triplet_settings& settings) {
      int const already_skipped = static_cast<int>(last.station - middle.station) - 1; // max_gap is for the triplet
      int const nearest         = static_cast<int>(middle.station) - 1;
      int const furthest        = std::max(0, nearest - (settings.max_gap - already_skipped));
      for (int station = nearest; station >= furthest; --station) {
        std::vector<const space_point*> good;
        for (auto const* point : stations[station]) {
          if (can_be_first(*point, middle, last, axes, settings)) {
            good.push_back(point);
          }
        }
        if (!good.empty()) {
          return good;
        }
      }
      return {};
    }

    // ---- field_axes_at()

    field_axes field_axes_at(const pos_3d& position, const magnetic_field& field) {
      auto const b      = field.at(position);
      double const size = std::hypot(b.x(), b.y());
      if (!(size > 0.)) {
        UFW_EXCEPT(
            std::invalid_argument,
            fmt::format("sand::tracker::seed_finder: the field at ({}, {}, {}) mm is ({}, {}, {}) T, it must have "
                        "a component across z.",
                        position.x(), position.y(), position.z(), b.x(), b.y(), b.z()));
      }
      plane_axis const along{b.x() / size, b.y() / size};
      plane_axis const across{-along.y, along.x};
      return {along, across};
    }

    // ---- line_through()

    state line_through(const space_point& first, const space_point& middle, const space_point& last,
                       const field_axes& axes) {
      auto const along  = fit_line({&first, &middle, &last}, axes.along);
      auto const across = fit_line({&first, &middle, &last}, axes.across);
      state line;
      line.z              = last.position.z();
      line.par[state::X]  = along.coordinate * axes.along.x + across.coordinate * axes.across.x;
      line.par[state::Y]  = along.coordinate * axes.along.y + across.coordinate * axes.across.y;
      line.par[state::TX] = along.slope * axes.along.x + across.slope * axes.across.x;
      line.par[state::TY] = along.slope * axes.along.y + across.slope * axes.across.y;
      return line;
    }

  } // namespace

} // namespace sand::tracker
