#pragma once

#include <kalman/measurement.hpp>

#include <geoinfo/tracker_info.hpp>

#include <tracker/digi.h>
#include <tracker/hit.h>

#include <cstddef>

/**
 * @file make_hit.hpp
 * @brief The tracker hit of a digit (sand::tracker::hit), with the wire of the geometry and the reconstruction
 *        calibration of the Kalman engine. Part of the module sand::tracker::tracker_hit_builder, its only user.
 */

namespace sand::tracker {

  /**
   * @brief The tracker hit of a digit.
   *
   * Centre and axis from the ends of the wire (midpoint, unit vector from head to tail), width the maximum drift
   * radius, time the interval of kalman::crossing_time() with the TDC of the digit, the radius and the length of the
   * wire.
   * See sand::tracker::hit.
   *
   * @param digit_index Position of the digit in its sand::tracker::digits collection
   * @param d           The digit
   * @param w           The wire of the digit: sand::geoinfo::tracker_info::wire_at(d.channel()). Precondition: it has a
   *                    length, as every wire of sand::geoinfo
   * @param cal         Reconstruction calibration, the one of the engine (kalman::engine::calibration())
   * @return The hit, whose crossing interval is finite (earliest, best and latest): the time windows
   *         (make_time_windows()) and the time order of the hits (time_ordered_hits()) rely on it and do not check it
   * @throws ufw::exception if the crossing interval is not finite (a digit with a TDC that is not finite)
   */
  sand::tracker::hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                              const sand::geoinfo::tracker_info::wire& w, const kalman::reco_calibration& cal);

} // namespace sand::tracker
