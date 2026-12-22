#pragma once

#include <kalman/measurement.hpp>

#include <geoinfo/tracker_info.hpp>

#include <tracker/digi.h>
#include <tracker/wire_hit.h>

#include <cstddef>

/**
 * @file tracker_hit.hpp
 * @brief The tracker hit of a digit (sand::tracker::wire_hit), with the wire of the geometry and the reconstruction
 *        calibration of the engine. Part of the engine layer (sand_tracker_kalman_engine).
 */

namespace sand::tracker::kalman {

  /**
   * @brief Interval of the times at which a particle can have crossed the plane of a wire, given its TDC.
   *
   * The measurement model of the library (docs/kalman/measurement_update.md, section "Measurement prediction h") is
   *
   *     TDC = t + d / v_d + L / v_w + t0_offset
   *
   * with d in [0, max_radius] the drift distance and L in [0, wire length] the distance of the closest approach from
   * the readout end. The crossing time t is then in
   *
   *     [TDC - (max_radius / v_d + length / v_w + t0_offset), TDC - t0_offset]
   *
   * and the best value is the midpoint.
   *
   * @param tdc         TDC [ns]
   * @param max_radius  Maximum drift radius of the cell [mm]
   * @param wire_length Length of the wire [mm]
   * @param cal         Reconstruction calibration (drift and wire velocities, offset)
   * @return The interval [ns]
   * @throws ufw::exception (from sand::reco::timerange) if the interval is not ordered or its midpoint is NaN, for
   *         example with a negative radius or length, or a NaN TDC
   */
  sand::reco::timerange crossing_time(double tdc, double max_radius, double wire_length, const reco_calibration& cal);

  /**
   * @brief The tracker hit of a digit.
   *
   * The position of the digit, its channel and its TDC, and the crossing-time interval of crossing_time() with the
   * TDC of the digit, the maximum radius and the length of the wire. See sand::tracker::wire_hit.
   *
   * @param digit_index Position of the digit in its sand::tracker::digits collection
   * @param d           The digit
   * @param w           The wire of the digit: sand::geoinfo::tracker_info::wire_at(d.channel())
   * @param cal         Reconstruction calibration, the one of the engine (engine::calibration())
   * @throws ufw::exception (from crossing_time()) if the interval is not ordered or its midpoint is NaN
   */
  sand::tracker::wire_hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                                   const sand::geoinfo::tracker_info::wire& w, const reco_calibration& cal);

} // namespace sand::tracker::kalman
