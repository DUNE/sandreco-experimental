#pragma once

#include <kalman/drift_model.hpp>
#include <kalman/state.hpp>

#include <common/sand.h>
#include <common/timerange.h>

#include <optional>
#include <string>

/**
 * @file measurement.hpp
 * @brief Measurement models for a single tracker wire.
 *
 * The same model describes a drift-chamber wire and a straw tube: it is the model of the fast digitizations
 * drift_fast_digi and stt_fast_digi (drift time to the closest approach plus signal propagation along the wire).
 *
 * A wire is a straight segment in a plane of constant z, from the readout end W0 (head) to the far end (tail). The
 * model only uses the wire geometry, so it works for any number of views and any stereo angle.
 *
 * Two models are provided:
 *  - wire_position: the wire is a coordinate measurement across the wire, with a flat error. Used in track finding.
 *  - wire_time: the measurement is the TDC time, predicted as
 *      t_{TDC} = t + L / v_w + side * d / v_d + t0_offset
 *    with t the track time on the wire plane, d the signed distance of closest approach between track and wire, L
 *    the distance from the closest approach point to the readout end, v_w and v_d the wire (signal) and drift
 *    velocities and side the left-right hypothesis. Used in the final fit. The drift term d / v_d is the x-t relation
 *    of drift_model (drift_model.hpp).
 *
 * The inverses of the time model are here too, so that the model is written only once: crossing_time() (the interval of
 * the track time t allowed by a TDC), drift_radius() (the drift distance from a TDC and a state) and wire_side() (the
 * side on which a state passes). So are the normal to a wire (wire_geometry::normal()) and the variance of a measured
 * time (reco_calibration::time_variance()).
 *
 * The two models return the predicted value and the 1 x 6 derivative row H with respect to the state on the wire plane.
 * The state passed in must already be on the wire plane (state.z == wire z).
 *
 * See docs/kalman/measurement_update.md, sections "Measurement prediction h" and "Projection matrix H", for the
 * formulas.
 */

namespace sand::tracker::kalman {

  /**
   * @brief Geometry of one wire, as used by the measurement models.
   *
   * Filled by the reconstruction modules from the wire description of the geometry service; the library does not
   * depend on it. The measurement models assume that the wire lies in a plane of constant z and has a direction: the
   * geometry service guarantees both when it is built (sand::geoinfo::tracker_info::plane), and they are preconditions
   * here.
   */
  class wire_geometry {
   public:
    /**
     * @brief Wire from its two ends.
     * @param head Readout end [mm]
     * @param tail Far end [mm]
     * @pre The two ends are at the same z, up to rounding, and differ in x or y (not checked: a wire along z or of zero
     *      length has a NaN direction, and the difference in z of the ends of a tilted wire is ignored by the models)
     */
    wire_geometry(const sand::pos_3d& head, const sand::pos_3d& tail);

    /// Readout end [mm]
    const sand::pos_3d& head() const { return m_head; }
    /// Far end [mm]
    const sand::pos_3d& tail() const { return m_tail; }
    /// Plane of the wire [mm]
    double z() const { return 0.5 * (m_head.z() + m_tail.z()); }
    /// Length of the wire [mm]
    double length() const { return m_length; }
    /// Unit vector along the wire, from head to tail (in the xy plane)
    void along(double& ux, double& uy) const {
      ux = m_ux;
      uy = m_uy;
    }
    /**
     * @brief Unit vector n = z x u = (-uy, ux) normal to the wire in the xy plane, u the vector of along().
     *
     * It gives the sign of the distance across the wire: positive on the side of n. See wire_side().
     */
    void normal(double& nx, double& ny) const {
      nx = -m_uy;
      ny = m_ux;
    }

   private:
    sand::pos_3d m_head;
    sand::pos_3d m_tail;
    double m_length;
    double m_ux;
    double m_uy;
  };

  /**
   * @brief What the reconstruction assumes about the detector response. Distinct from the simulation parameters.
   *
   * No default values: every tunable parameter comes from the configuration (keys `calibration.*` of the engine). The
   * members start at NaN (not set), which check(const reco_calibration&) rejects; code that builds the struct directly
   * sets every member.
   */
  struct reco_calibration {
    drift_model drift;                        ///< Relation between drift distance and drift time, with v_d
    double wire_velocity{sand::utils::s_nan}; ///< v_w, signal propagation along the wire [mm/ns]
    /**
     * @brief Total resolution on the measured time [ns]: its square is the measurement variance of the time update.
     *
     * It includes the TDC resolution and the intrinsic spatial resolution sigma_x of the cell, converted to time:
     * sigma_t^2 = sigma_{TDC}^2 + (sigma_x / v_d)^2. The current fast digitizations (drift_fast_digi, stt_fast_digi)
     * smear only the TDC time, so with them it equals their sigma_tdc; the spatial term will be added when the
     * digitization models it. See docs/kalman/measurement_update.md, section
     * "Measurement noise V".
     */
    double time_resolution{sand::utils::s_nan};
    double t0_offset{sand::utils::s_nan}; ///< Fixed electronics offset [ns]

    /// Variance V = time_resolution^2 of a measured time [ns^2]
    double time_variance() const { return time_resolution * time_resolution; }
  };

  /**
   * @brief Check a calibration: the check of its owner, the engine, on its configuration.
   * @param cal The calibration
   * @return The first problem, naming the key of the engine (calibration.drift_velocity, calibration.wire_velocity,
   *         calibration.time_resolution: finite and positive; calibration.t0_offset: finite), or nothing; NaN (not
   *         set) is a problem
   */
  std::optional<std::string> check(const reco_calibration& cal);

  /// Predicted measurement and its derivative with respect to the state.
  struct prediction {
    double value{0}; ///< Predicted measurement
    vector_t H{};    ///< d(value)/d(state): a 1 x 6 row, stored as a vector
  };

  /**
   * @brief Signed coordinate of the track across the wire, on the wire plane.
   *
   * The coordinate is n . (x - head) with n the normal to the wire (wire_geometry::normal()). The measured value for a
   * wire with no drift information is 0, with variance pitch^2 / 12 or max_radius^2 / 3.
   * See docs/kalman/measurement_update.md, section "Measurement prediction h".
   *
   * @param s State on the wire plane
   * @param w Wire
   */
  prediction wire_position(const state& s, const wire_geometry& w);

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
     * @param w   Wire
     * @param d   Output: signed distance of closest approach [mm]
     * @param L   Output: distance of the closest point on the wire from the readout end [mm]
     */
    void wire_distance(const vector_t& par, const wire_geometry& w, double& d, double& L);

  } // namespace detail

  /**
   * @brief Predicted TDC time for a wire, and its derivatives.
   *
   * The model is
   *
   *     t_{TDC} = t + L / v_w + side * d / v_d + t0_offset
   *
   * with d and L from detail::wire_distance() and d / v_d the drift_model::time() of d. The drift time is |d| / v_d,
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
   * @param s    State on the wire plane
   * @param w    Wire
   * @param side Left-right hypothesis: +1 or -1, the sign of the distance d
   * @param cal  Reconstruction calibration
   */
  prediction wire_time(const state& s, const wire_geometry& w, int side, const reco_calibration& cal);

  /**
   * @brief The side of the wire on which a track passes: the sign of the distance of closest approach d.
   *
   * It is the hypothesis of wire_time() with which the drift time side * d / v_d is not negative.
   *
   * Precondition: the state is on the wire plane and its x, y, tx, ty are finite (not checked).
   *
   * @param s State on the wire plane; only x, y, tx, ty are used
   * @param w Wire
   * @return +1 if d >= 0 (the side of wire_geometry::normal(); a track through the wire included), -1 otherwise
   */
  int wire_side(const state& s, const wire_geometry& w);

  /**
   * @brief Drift distance that a TDC gives for a track: the time model of wire_time() solved for side * d.
   *
   *     r = v_d (TDC - t - L / v_w - t0_offset)
   *
   * with t the time of the state and L the distance along the wire of the closest approach of the state. It does not
   * depend on the side, nor on the distance d of the state. With the TDC predicted by wire_time() for the same state
   * and a side, it gives side * d, up to rounding.
   *
   * Precondition: the state is on the wire plane (not checked).
   *
   * @param s   State on the wire plane; q/p is not used
   * @param w   Wire
   * @param tdc TDC [ns]
   * @param cal Reconstruction calibration
   * @return The drift distance [mm]. Not bounded: negative for a TDC earlier than the model allows at d = 0, and it can
   *         be larger than the cell
   */
  double drift_radius(const state& s, const wire_geometry& w, double tdc, const reco_calibration& cal);

  /**
   * @brief Interval of the times at which a particle can have crossed the plane of a wire, given its TDC.
   *
   * The time model of wire_time() solved for t, with the right side (drift time |d| / v_d), for all |d| in
   * [0, max_radius] and all L in [0, wire_length]. The crossing time t is then in
   *
   *     [TDC - (max_radius / v_d + wire_length / v_w + t0_offset), TDC - t0_offset]
   *
   * and the best value is the midpoint. The time resolution is not included.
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

} // namespace sand::tracker::kalman
