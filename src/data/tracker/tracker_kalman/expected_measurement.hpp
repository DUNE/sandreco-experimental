#pragma once

#include <tracker/state.h>

#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/wire_calibration.hpp>

/**
 * @file expected_measurement.hpp
 * @brief What the measurements of a wire are expected to give for a track state.
 *
 * The same model describes a drift-chamber wire and a straw tube: it is the model of the fast digitizations
 * drift_fast_digi and stt_fast_digi (drift time to the closest approach plus signal propagation along the wire).
 *
 * A wire is a straight segment in a plane of constant z, from the readout end W0 (head) to the far end (tail). The
 * model only uses the wire geometry, so it works for any number of views and any stereo angle.
 *
 * Two models are provided:
 *  - expected_distance(): the wire is a coordinate measurement across the wire, with a flat error. Used in track
 *    finding.
 *  - expected_tdc(): the measurement is the TDC time, predicted as
 *      t_{TDC} = t + L / v_w + side * d / v_d + t0
 *    with t the track time on the wire plane, d the signed distance of closest approach between track and wire, L
 *    the distance from the closest approach point to the readout end, v_w and v_d the wire (signal) and drift
 *    velocities and side the left-right hypothesis. Used in the final fit.
 *
 * wire_side() gives the side on which a state passes. The state passed in must already be on the wire plane
 * (state.z == wire z).
 *
 * See docs/kalman/measurement_update.md, sections "Measurement prediction h" and "Projection matrix H", for the
 * formulas.
 */

namespace sand::tracker::kalman {

  /// What a measurement is expected to give for a state.
  struct expected_measurement {
    double value;                ///< The expected value
    state::vector_t derivatives; ///< d(value)/d(state): the 1 x 6 row H, stored as a vector
  };

  /**
   * @brief Expected signed distance of the track from the wire, in the plane of the wire.
   *
   * The distance is n . (x - head) with n the normal to the wire (wire_axes). The measured value for a wire with no
   * drift information is 0, with variance pitch^2 / 12 or max_radius^2 / 3.
   * See docs/kalman/measurement_update.md, section "Measurement prediction h".
   *
   * @param s    State on the wire plane
   * @param wire Wire
   */
  expected_measurement expected_distance(const state& s, const geoinfo::tracker_info::wire& wire);

  namespace detail {

    /**
     * @brief Signed distance of closest approach d and distance L from the readout end, for a straight local track.
     *
     * Near the wire plane the track is the straight line P(lambda) = P0 + lambda v, with v = (tx, ty, 1) and
     * P0 = (x, y, z) its point on the wire plane. The wire is W(mu) = W0 + mu u, with W0 the readout end and
     * u = (ux, uy, 0) the unit vector from head to tail. Delta = P0 - W0 has zero z component (same plane).
     *
     * The signed distance of closest approach is the projection of Delta on the common normal v x u:
     *
     *     d = Delta . (v x u) / |v x u|
     *
     * with v x u = (-uy, ux, uy tx - ux ty) and |v x u| = rho = sqrt(1 + t_n^2), which gives
     *
     *     d = n . Delta / rho,   n = (-uy, ux),   t_n = n . (tx, ty)
     *
     * d > 0 when the track passes on the side of n. L is the value of mu that minimises
     * |P0 + lambda v - W0 - mu u|^2 over lambda and mu:
     *
     *     L = (Delta.u - (Delta.v)(u.v)/(v.v)) / (1 - (u.v)^2/(v.v))
     *
     * See docs/kalman/measurement_update.md, section "Measurement prediction h".
     *
     * @param par State vector on the wire plane
     * @param wire Wire
     * @param d   Output: signed distance of closest approach [mm]
     * @param L   Output: distance of the closest point on the wire from the readout end [mm]
     */
    void wire_distance(const state::vector_t& par, const geoinfo::tracker_info::wire& wire, double& d, double& L);

  } // namespace detail

  /**
   * @brief Expected TDC time of a wire, and its derivatives.
   *
   * The model is
   *
   *     t_{TDC} = t + L / v_w + side * d / v_d + t0
   *
   * with d and L from detail::wire_distance(). The drift time is |d| / v_d,
   * but |d| is not differentiable at d = 0, so the model uses side * d with a fixed left-right hypothesis. With
   * the right hypothesis (side = sign of d) the term equals |d| / v_d and is never subtracted. With the wrong one it
   * predicts a negative drift time, and the residual is about 2 |d| / v_d: large only far from the wire, where the
   * deterministic annealing filter, which treats the two sides as competing measurements, gives that hypothesis a low
   * weight. Close to the wire (2 |d| / v_d comparable with the time resolution) the two hypotheses cannot be told
   * apart.
   *
   * The derivative row H is computed analytically from the same side-fixed model. See
   * docs/kalman/measurement_update.md, section "Projection matrix H".
   *
   * The crossing interval of a hit (sand::tracker::hit_builder) is this model solved for t: the two must change
   * together.
   *
   * @param s    State on the wire plane
   * @param wire Wire
   * @param side Left-right hypothesis: +1 or -1, the sign of the distance d
   * @param calibration Calibration of the wire
   */
  expected_measurement expected_tdc(const state& s, const geoinfo::tracker_info::wire& wire, int side,
                                    const wire_calibration& calibration);

  /**
   * @brief The side of the wire on which a track passes: the sign of the distance of closest approach d.
   *
   * It is the hypothesis of expected_tdc() with which the drift time side * d / v_d is not negative.
   *
   * Precondition: the state is on the wire plane and its x, y, tx, ty are finite (not checked).
   *
   * @param s State on the wire plane; only x, y, tx, ty are used
   * @param wire Wire
   * @return +1 if d >= 0 (the side of the normal of wire_axes; a track through the wire included), -1 otherwise
   */
  int wire_side(const state& s, const geoinfo::tracker_info::wire& wire);

} // namespace sand::tracker::kalman
