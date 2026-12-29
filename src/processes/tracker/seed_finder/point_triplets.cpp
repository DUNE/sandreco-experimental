#include "point_triplets.hpp"

#include <ufw/utils.hpp>

#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace sand::tracker {

  namespace {

    using point_list = std::vector<const space_point*>;

    /// The points of each station, by its position along z
    std::vector<point_list> by_station(const std::vector<space_point>& points) {
      std::vector<point_list> stations(points.empty() ? 0 : points.back().station + 1);
      for (auto const& point : points) {
        stations[point.station].push_back(&point);
      }
      return stations;
    }

    /// The suitable points of the nearest station upstream of a point that has one
    template <typename Suitable>
    point_list nearest_upstream(const std::vector<point_list>& stations, const space_point& from, int max_gap,
                                const Suitable& suitable) {
      point_list found;
      for (int gap = 0; gap <= max_gap && found.empty(); ++gap) {
        std::size_t const step = 1 + static_cast<std::size_t>(gap);
        if (step > from.station) {
          break;
        }
        for (auto const* point : stations[from.station - step]) {
          if (suitable(*point)) {
            found.push_back(point);
          }
        }
      }
      return found;
    }

    /// A unit vector in the plane of the wires
    struct plane_axis {
      double x, y;

      double coordinate(const space_point& p) const { return x * p.position.x() + y * p.position.y(); }
      double variance(const space_point& p) const {
        return x * x * p.covariance(0, 0) + 2. * x * y * p.covariance(0, 1) + y * y * p.covariance(1, 1);
      }
    };

    /// The directions of the plane of the wires along the field, where a track does not bend, and across it
    struct field_axes {
      plane_axis along;
      plane_axis across;
    };

    field_axes axes_at(const pos_3d& position, const magnetic_field& field) {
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
      return {along, {-along.y, along.x}};
    }

    double slope(const space_point& upstream, const space_point& downstream, const plane_axis& axis) {
      return (axis.coordinate(downstream) - axis.coordinate(upstream))
           / (downstream.position.z() - upstream.position.z());
    }

    struct fitted_line {
      double value; ///< At the last point
      double slope;
      double chi2;
    };

    /// Straight line in z by least squares, for one coordinate of three points
    fitted_line fit_line(const std::array<const space_point*, 3>& points, const plane_axis& axis) {
      double s = 0., s_z = 0., s_u = 0., s_zz = 0., s_zu = 0.;
      double const z_last = points.back()->position.z();
      for (auto const* p : points) {
        double const weight = 1. / axis.variance(*p), z = p->position.z() - z_last, u = axis.coordinate(*p);
        s += weight;
        s_z += weight * z;
        s_u += weight * u;
        s_zz += weight * z * z;
        s_zu += weight * z * u;
      }
      fitted_line line{};
      line.slope = (s * s_zu - s_z * s_u) / (s * s_zz - s_z * s_z);
      line.value = (s_u - line.slope * s_z) / s;
      for (auto const* p : points) {
        double const distance = axis.coordinate(*p) - line.value - line.slope * (p->position.z() - z_last);
        line.chi2 += distance * distance / axis.variance(*p);
      }
      return line;
    }

    /// The state of the two lines, along and across the field
    state state_of(const fitted_line& along, const fitted_line& across, const field_axes& axes, double z) {
      state line;
      line.z              = z;
      line.par[state::X]  = along.value * axes.along.x + across.value * axes.across.x;
      line.par[state::Y]  = along.value * axes.along.y + across.value * axes.across.y;
      line.par[state::TX] = along.slope * axes.along.x + across.slope * axes.across.x;
      line.par[state::TY] = along.slope * axes.along.y + across.slope * axes.across.y;
      return line;
    }

    /// The triplets with the given middle and last points, with at most max_gap stations skipped before the middle one
    std::vector<point_triplet> complete(const std::vector<point_list>& stations, const space_point& middle,
                                        const space_point& last, int max_gap, const field_axes& axes,
                                        const triplet_settings& settings) {
      auto const suitable = [&](const space_point& first) {
        return overlap(overlap(first.time, middle.time), last.time).exists(settings.time_tolerance)
            && std::abs(slope(first, middle, axes.across)) <= settings.max_slope
            && fit_line({&first, &middle, &last}, axes.along).chi2 <= settings.max_line_chi2;
      };
      std::vector<point_triplet> triplets;
      for (auto const* first : nearest_upstream(stations, middle, max_gap, suitable)) {
        std::array<const space_point*, 3> const points{first, &middle, &last};
        triplets.push_back(
            {points, state_of(fit_line(points, axes.along), fit_line(points, axes.across), axes, last.position.z())});
      }
      return triplets;
    }

  } // namespace

  std::vector<point_triplet> join_points(const std::vector<space_point>& points, const magnetic_field& field,
                                         const triplet_settings& settings) {
    auto const stations = by_station(points);
    std::vector<point_triplet> triplets;
    for (auto const& last : points) {
      auto const suitable = [&](const space_point& middle) {
        return overlap(middle.time, last.time).exists(settings.time_tolerance)
            && std::abs(slope(middle, last, axes_at(middle.position, field).across)) <= settings.max_slope;
      };
      for (auto const* middle : nearest_upstream(stations, last, settings.max_gap, suitable)) {
        int const skipped = static_cast<int>(last.station - middle->station) - 1;
        auto const found =
            complete(stations, *middle, last, settings.max_gap - skipped, axes_at(middle->position, field), settings);
        triplets.insert(triplets.end(), found.begin(), found.end());
      }
    }
    return triplets;
  }

} // namespace sand::tracker
