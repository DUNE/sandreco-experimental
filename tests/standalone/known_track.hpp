#pragma once

#include <tracker_test_context.hpp>

#include <geoinfo/geoinfo.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <particle_table/particle.hpp>
#include <tracker/state.h>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/tracker_kalman.hpp>

#include <cmath>
#include <cstddef>
#include <vector>

/**
 * @file known_track.hpp
 * @brief The hits of a known track on the wires of the test geometry, for the tests of the seeds and of the fit.
 */

namespace sand::test {

  /// The particle of the tracks, where a test does not choose another one
  inline sand::particle const pion{211, "pi+", 139.57039, 1., "Meson"};

  inline const tracker::tracker_kalman& propagator() { return tracker_context().instance<tracker::tracker_kalman>(); }

  /// A track that starts 10 mm upstream of the first plane, in (dx, dy) from the middle of its middle wire
  inline tracker::state track(double dx, double dy, double tx, double ty, double momentum, int charge, double time) {
    using tracker::state;
    auto const* plane = tracker_context().instance<geoinfo>().tracker().get_plane_by_z_order(0);
    auto const* wire  = plane->wires[plane->wires.size() / 2];
    state s;
    s.z               = plane->z - 10.;
    s.par[state::X]   = 0.5 * (wire->head.x() + wire->tail.x()) + dx;
    s.par[state::Y]   = 0.5 * (wire->head.y() + wire->tail.y()) + dy;
    s.par[state::TX]  = tx;
    s.par[state::TY]  = ty;
    s.par[state::QOP] = charge / momentum;
    s.par[state::T]   = time;
    return s;
  }

  /// The track on another plane
  inline tracker::state at_plane(const tracker::state& track, double z, const particle& particle = pion) {
    return propagator().propagate_to_plane(track, z, particle, 0.).value().state;
  }

  /// The hits of a track in some stations, given by position along z: the nearest wire of every plane, with its exact
  /// TDC
  inline std::vector<tracker::kalman::located_hit>
  exact_hits(const tracker::state& track, const std::vector<std::size_t>& stations, const particle& particle = pion) {
    auto& context           = tracker_context();
    auto const& geometry    = context.instance<geoinfo>().tracker();
    auto const& calibration = context.instance<tracker::tracker_calibration>();
    std::vector<tracker::kalman::located_hit> hits;
    for (auto station : stations) {
      for (auto const& plane : geometry.planes(*geometry.get_station_by_z_order(station))) {
        auto const state    = at_plane(track, plane.z, particle);
        auto const distance = [&](const geoinfo::tracker_info::wire* wire) {
          return std::abs(tracker::kalman::expected_distance(state, *wire).value);
        };
        auto const* wire = *std::min_element(plane.wires.begin(), plane.wires.end(),
                                             [&](auto const* a, auto const* b) { return distance(a) < distance(b); });
        auto const& constant = calibration.at(*wire);
        double const tdc     = propagator().expected_tdc(state, *wire, tracker::kalman::wire_side(state, *wire)).value;
        hits.push_back({hits.size(), wire, constant, tdc,
                        crossing_interval(tdc, wire->max_radius, wire->length(), constant), geometry.place(*wire)});
      }
    }
    return hits;
  }

} // namespace sand::test
