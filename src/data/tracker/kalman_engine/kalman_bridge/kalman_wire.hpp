#pragma once

#include <common/timerange.h>
#include <tracker/wire_hit.h>

#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/tracker_calibration.hpp>

#include <cstddef>

/**
 * @file kalman_wire.hpp
 * @brief A hit with its wire and its place in the geometry (located_hit), as the seed finder and the track finder use
 *        it. Part of the bridge between the tracker types and the Kalman library (kalman_bridge/ of
 *        sand_tracker_kalman_engine).
 */

namespace sand::tracker::kalman {

  /**
   * @brief A hit of the `tracker_hits` store with its wire, as the seed finder and the track finder see it.
   *
   * Its place in the tracker: the station along z, the view, the plane in its station and along z in the tracker, and
   * the identifier of the wire (hits with the same identifier share the wire). Built by make_located_hit().
   */
  struct located_hit {
    std::size_t hit;                               ///< Position of the hit in the `tracker_hits` store
    const sand::geoinfo::tracker_info::wire* wire; ///< Its wire, not owned
    wire_calibration calibration;                  ///< The constants of its wire
    double tdc;                                    ///< TDC [ns]
    /// Interval of the times at which the particle can have crossed the plane of the wire,
    /// sand::tracker::wire_hit::crossing_interval() [ns]
    sand::reco::timerange crossing_interval;
    sand::geoinfo::tracker_info::wire_place place; ///< Place of its wire, sand::geoinfo::tracker_info::place()
  };

  /**
   * @brief The hit of a key of the store with its wire, from the geometry: the wire is
   *        tracker.wire_at(hit.channel()), its place tracker.place() of it.
   * @param key     Key of a hit of the store (from the store, as those of a spill_slice: not checked here)
   * @param hits    The `tracker_hits` store
   * @param tracker The tracker of the geometry
   * @param calibration The calibration of its wires
   * @throws ufw::exception (from sand::geoinfo::tracker_info::wire_at()) if the channel of the hit is not a wire of the
   *         geometry. wire_at() searches the stations: build the wire hits of an event once.
   */
  located_hit make_located_hit(sand::tracker::tracker_hits_index key, const sand::tracker::tracker_hits& hits,
                               const sand::geoinfo::tracker_info& tracker, const tracker_calibration& calibration);

} // namespace sand::tracker::kalman
