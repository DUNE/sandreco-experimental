#pragma once

#include <common/timerange.h>
#include <tracker/wire_hit.h>

#include <geoinfo/tracker_info.hpp>
#include <tracker_kalman/expected_measurement.hpp>

#include <cstddef>

/**
 * @file kalman_wire.hpp
 * @brief The wires of the geometry (sand::geoinfo::tracker_info) as the Kalman library takes them, and a hit with its
 *        wire and its place in the geometry (located_hit), as the seeding and the track finding use it. Part of the
 *        bridge between the tracker types and the Kalman library (kalman_bridge/ of sand_tracker_kalman_engine).
 */

namespace sand::tracker::kalman {

  /// The wire of the geometry as the measurement models take it
  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w);

  /**
   * @brief A hit of the `tracker_hits` store with its wire, as the seeders and the track finding see it.
   *
   * The wire is given three times, each as one user needs it: as a Kalman wire for the measurement model, as the
   * wire of the geometry (its neighbours, sand::geoinfo::tracker_info::wire::is_adjacent()), and by its place in the
   * tracker: the station along z, the view, the plane in its station and along z in the tracker, and the identifier
   * of the wire (hits with the same identifier share the wire). Built by make_located_hit().
   */
  struct located_hit {
    std::size_t hit;    ///< Position of the hit in the `tracker_hits` store
    wire_geometry wire; ///< Its wire, as the measurement models take it
    /// Its wire in the geometry; null for a hit built by hand on a wire of no geometry (tests)
    const sand::geoinfo::tracker_info::wire* geometry;
    double max_radius; ///< Maximum drift radius of the cell [mm], sand::geoinfo::tracker_info::wire::max_radius
    double tdc;        ///< TDC [ns]
    /// Interval of the times at which the particle can have crossed the plane of the wire,
    /// sand::tracker::wire_hit::crossing_interval() [ns]
    sand::reco::timerange crossing_interval;
    sand::geoinfo::tracker_info::wire_place place; ///< Place of its wire, sand::geoinfo::tracker_info::place()
  };

  /**
   * @brief The hit of a key of the store with its wire, from the geometry: the wire is
   *        tracker.wire_at(hit.channel()), its place tracker.place() of it.
   * @param key     Key of a hit of the store (from the store, as hits_per_window() gives them: not checked here)
   * @param hits    The `tracker_hits` store
   * @param tracker The tracker of the geometry
   * @throws ufw::exception (from sand::geoinfo::tracker_info::wire_at()) if the channel of the hit is not a wire of the
   *         geometry. wire_at() searches the stations: build the wire hits of an event once.
   */
  located_hit make_located_hit(sand::tracker::tracker_hits_index key, const sand::tracker::tracker_hits& hits,
                               const sand::geoinfo::tracker_info& tracker);

} // namespace sand::tracker::kalman
