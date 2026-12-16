#pragma once

#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <array>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <vector>

/**
 * @file seeding_utilities.hpp
 * @brief The algorithm of the seed finder of the tracker on plain inputs: groups of adjacent wires, station points,
 *        triplets of stations with a circle in the bending plane, and the fit of the TDC of the wires that refines the
 *        state and gives the time of the seed.
 *
 * Used through the global sand::tracker::seeding::seed_builder (seed_builder.hpp), which chains these steps on the
 * hits of a time window (build_seeds(), triplet_seeding.hpp) with the stations of sand::geoinfo: by the module
 * sand::tracker::seed_finder on all the hits of each window, and by the reseeding of
 * sand::tracker::tracker_track_finder on the hits that no accepted track uses. The steps are checked on their own by
 * the standalone test tracker_seeding_utilities on constructed wires. Nothing here reads sand::geoinfo or the Monte
 * Carlo truth. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

namespace sand::tracker::seeding {

  /// A quiet NaN; also the value of a floating-point setting that is not set, which fails every range check
  inline constexpr double s_nan = std::numeric_limits<double>::quiet_NaN();

  /// Value of an integer setting that is not set: below the range of every integer setting (all are >= 0), so that a
  /// key forgotten in the reading code fails the check() of the settings
  inline constexpr int s_unset_int = -1;

  /**
   * @brief One hit of a time window, as the seed finder sees it: its wire, its station and view, its TDC.
   *
   * The view is the position of the direction of the wire among the distinct wire directions of its station, so that
   * the wires of one view are parallel.
   */
  struct seed_hit {
    std::size_t hit;                           ///< Position of the hit in the store `tracker_hits`
    sand::tracker::kalman::wire_geometry wire; ///< Its wire
    double max_radius;                         ///< Maximum drift radius of the cell [mm]
    double tdc;                                ///< TDC [ns]
    std::size_t station;                       ///< Position of the station of the wire in the stations ordered by z
    std::size_t view;                          ///< View of the wire in its station
    std::size_t wire_id;                       ///< Identifier of the wire: hits with the same identifier share the wire
  };

  /**
   * @brief A group of hits of one view of one station whose wires are adjacent: the wires a particle lights crossing
   *        the view.
   *
   * The coordinate of a wire is n . W0, with n = z x u = (-u_y, u_x) the normal to the wire in the xy plane, u the unit
   * vector from head to tail and W0 its head: the line n . (x, y) = c is the projection of the wire on the plane. The
   * coordinate of the group is the mean over its distinct wires, and its uncertainty (span + 2 max_radius) / sqrt(12)
   * covers a particle anywhere in the cells of the group.
   */
  struct wire_group {
    std::size_t station{0};           ///< Station, by position in z order
    std::size_t view{0};              ///< View in the station
    std::vector<std::size_t> members; ///< Positions of its hits in the input of make_groups(), increasing
    double nx{s_nan};                 ///< x of the normal n = (-u_y, u_x) to the wires
    double ny{s_nan};                 ///< y of the normal to the wires
    double coordinate{s_nan};         ///< Mean of n . W0 over its distinct wires [mm]
    double sigma{s_nan};              ///< Uncertainty of the coordinate [mm]
    double z{s_nan};                  ///< Mean z of its distinct wires [mm]
  };

  /**
   * @brief The groups of adjacent wires of a set of hits.
   *
   * Two hits are in the same group if they are in the same station and view and their wires are the same wire or
   * adjacent (adjacent(), on positions in hits), directly or through other hits of the group. The groups are ordered
   * by station, view, coordinate and first member, so that the order depends on the hits only.
   *
   * @param hits     The hits
   * @param adjacent Whether the wires of two hits, by position in hits, are adjacent; called only for two hits of the
   *                 same station and view on different wires
   * @return The groups
   */
  std::vector<wire_group> make_groups(const std::vector<seed_hit>& hits,
                                      const std::function<bool(std::size_t, std::size_t)>& adjacent);

  /// Settings of the station points (keys `points.*` of sand::tracker::seeding::seed_builder); NaN until set.
  struct point_config {
    double max_chi2{s_nan};     ///< Largest chi2 (1 degree of freedom) of the three views of a point, > 0
    double min_crossing{s_nan}; ///< Least |sin| of the angle between the wires of two views that cross, in (0, 1]
  };

  /**
   * @brief Check the settings of the station points.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid;
   *         NaN (not set) and infinite values are problems
   */
  std::optional<std::string> check(const point_config& cfg);

  /**
   * @brief A point of a station: where the groups of two or three views cross, with its uncertainty.
   *
   * The position is the least-squares solution of n_k . (x, y) = c_k over its groups k, each with the uncertainty of
   * its coordinate, and the covariance its inverse normal matrix. With stereo views the coordinate across the wires
   * (about y for wires along x) is measured by every view, the one along them only through the stereo angle, with an
   * uncertainty larger by about 1 / sin(stereo angle).
   */
  struct station_point {
    std::size_t station{0};                         ///< Station, by position in z order
    std::vector<std::size_t> groups;                ///< Its groups, by position in the input of make_station_points()
    double x{s_nan};                                ///< Position [mm]
    double y{s_nan};                                ///< Position [mm]
    double z{s_nan};                                ///< Mean z of its groups [mm]
    std::array<double, 3> cov{s_nan, s_nan, s_nan}; ///< Covariance of (x, y): xx, xy, yy [mm^2]
    double chi2{0.};                                ///< chi2 of the views (1 degree of freedom with three, 0 with two)

    /// Number of views of the point: 2 (flagged, no third view) or 3
    int views() const { return static_cast<int>(groups.size()); }
  };

  /**
   * @brief The points of one station from its groups.
   *
   * - Three views: every triple of groups of three distinct views is a point if its chi2 is at most max_chi2. The
   *   third view removes the ghosts, the crossings of the groups of different particles.
   * - Two views: a pair of groups of two views that cross (|sin| of the angle of their wires at least min_crossing)
   *   is a point, flagged by views() == 2, if neither group is in a point of three views: the views of a particle
   *   with a group missing in the third view (an inefficiency, the edge of a view), or a station with two views.
   *
   * The points are ordered by number of views (three first), then by their groups.
   *
   * @param groups The groups of one station (make_groups())
   * @param cfg    Settings
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws std::invalid_argument if the groups are not all of one station
   */
  std::vector<station_point> make_station_points(const std::vector<wire_group>& groups, const point_config& cfg);

  /**
   * @brief The axes of the bending plane, from the field: the plane orthogonal to B.
   *
   * - b: unit vector along B, the axis of the non-bending coordinate;
   * - w: the unit vector of the plane orthogonal to B closest to +z, (z - (z . b) b) normalised, along which the
   *   particles move;
   * - v = b x w, the coordinate of the bending plane across the motion.
   *
   * In the uniform field of SAND, along x, b = x, w = z and v = -y.
   */
  struct bending_frame {
    std::array<double, 3> b; ///< Along the field
    std::array<double, 3> w; ///< In the bending plane, closest to +z
    std::array<double, 3> v; ///< In the bending plane, b x w
    double field;            ///< |B| [T]
  };

  /**
   * @brief The bending frame of a field value.
   * @param field   Field [T]
   * @param min_sin Least sine of the angle between B and z: a field along z bends in the xy plane, and three points at
   *                different z do not measure that curvature
   * @throws std::invalid_argument if the field is zero or its angle with z has a sine below min_sin
   */
  bending_frame make_bending_frame(const std::array<double, 3>& field, double min_sin);

  /// Settings of the triplets (keys `triplets.*` of sand::tracker::seeding::seed_builder); NaN or s_unset_int: not set.
  struct triplet_config {
    double max_slope{s_nan};     ///< Largest |dv/dw| between two points of a triplet, in the bending plane, > 0
    double max_line_chi2{s_nan}; ///< Largest chi2 of the line through the three points in the non-bending plane, > 0
    /// Stations skipped at most between the first and last station, >= 0 (above 1: not studied)
    int max_gap{s_unset_int};
  };

  /**
   * @brief Check the settings of the triplets.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid
   */
  std::optional<std::string> check(const triplet_config& cfg);

  /**
   * @brief Three station points, upstream to downstream, the circle through them and the state it gives.
   */
  struct triplet {
    std::array<std::size_t, 3> points{}; ///< The points, by position in their input, upstream to downstream
    double line_chi2{s_nan};             ///< chi2 of the line in the non-bending plane
    sand::tracker::kalman::state state;  ///< State on the plane z_seed from the circle and the line; T not set (0)
  };

  /**
   * @brief The state of three points: circle in the bending plane, straight line in the non-bending coordinate
   *        versus the arc length.
   *
   * The circle through the three points projected on the plane (w, v) gives the direction at the last point and the
   * radius R; the momentum transverse to B is kappa |q| |B| R with kappa = CLHEP::c_light * CLHEP::tesla, and the line
   * u(s) = b . P versus the arc length s gives the slope of the motion along B, so that p = p_T sqrt(1 + (du/ds)^2).
   * The sign of the charge is the one for which the centre of the circle is on the side of v x B, v the direction of
   * motion, assumed towards +w (downstream). Collinear points give q/p = 0. The position is the last point moved in a
   * straight line to z_seed, the slopes those of the direction there.
   *
   * @param p1, p2, p3 Points, upstream to downstream (increasing z)
   * @param frame      Bending frame
   * @param z_seed     Plane of the state [mm]
   * @param line_chi2  Output: chi2 of the line u(s), from the variances of b . P of the points
   * @return The state, direction +1, T = 0 and a zero covariance; std::nullopt if two points coincide in the bending
   *         plane, if the motion at the last point is not towards +w and +z, or if a point has no variance along B
   */
  std::optional<sand::tracker::kalman::state> circle_state(const station_point& p1, const station_point& p2,
                                                           const station_point& p3, const bending_frame& frame,
                                                           double z_seed, double& line_chi2);

  /**
   * @brief The triplets of a set of points ending on one point: the stations upstream of it within 2 + max_gap, at
   *        most max_gap stations skipped, with the cuts of cfg.
   *
   * @param points The points of the window, ordered by station
   * @param last   The downstream point of the triplets
   * @param used   Whether each point is already in a seed: those are skipped
   * @param frame  Bending frame
   * @param z_seed Plane of the state of the triplets: called with the most downstream wire plane of the groups of
   *               last, given by the caller as a function of the three points
   * @param cfg    Settings
   * @return The triplets, ordered by the stations of the first and second point (nearest first), then by points
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  std::vector<triplet> make_triplets(const std::vector<station_point>& points, std::size_t last,
                                     const std::vector<bool>& used, const bending_frame& frame,
                                     const std::function<double(const std::array<std::size_t, 3>&)>& z_seed,
                                     const triplet_config& cfg);

  /**
   * @brief Whether the time of a seed is compatible with its time window [earliest, latest): t >= earliest - tolerance
   *        and t < latest + tolerance, the window half-open as those of sand::tracker::spill_slicer.
   *
   * The window holds the whole crossing intervals of its hits, so the crossing time of a particle of the window is
   * inside it but for the TDC resolution; the tolerance allows for it.
   *
   * @param t         Time of the seed [ns]
   * @param earliest  Start of the window [ns]
   * @param latest    End of the window, excluded [ns]
   * @param tolerance Largest distance outside the window [ns], >= 0
   * @return false for a NaN time
   */
  bool time_in_window(double t, double earliest, double latest, double tolerance);

  /// Settings of the fit of the TDC of the wires of a seed (keys `fit.*` of sand::tracker::seeding::seed_builder); NaN,
  /// s_unset_int or empty until set.
  struct fit_config {
    int max_iterations{s_unset_int}; ///< Largest number of Gauss-Newton iterations, >= 1
    double convergence{s_nan};       ///< The fit stops when the time changes by less [ns], > 0
    double prior_position{s_nan};    ///< Standard deviation of the prior on x and y of the initial state [mm], > 0
    double prior_slope{s_nan};       ///< Standard deviation of the prior on tx and ty [1], > 0
    double prior_qop{s_nan};         ///< Standard deviation of the prior on q/p [1/MeV], > 0
    /// Offsets of the starting points of the fit along the bending coordinate [mm], the first usually 0: each start
    /// gives the fit other sides of the wires to begin with; the fit of smallest chi2 is kept. Not empty: an empty
    /// list is the value of the setting not set
    std::vector<double> start_offsets;
    /// A fit from another start whose chi2 exceeds the smallest by at most this is an ambiguity: its time difference
    /// is reported in fit_result::ambiguity, >= 0
    double ambiguity_chi2{s_nan};
  };

  /**
   * @brief Check the settings of the fit of a seed.
   * @return The first problem, naming the key of sand::tracker::seeding::seed_builder, or nothing if they are valid
   */
  std::optional<std::string> check(const fit_config& cfg);

  /// Result of fit_seed().
  struct fit_result {
    bool ok{false};                     ///< The fit converged; the other members are valid only then
    std::string reason;                 ///< Why the fit failed
    sand::tracker::kalman::state state; ///< Fitted state on the seed plane, with the covariance of the fit
    double chi2{s_nan};                 ///< chi2 of the TDC
    int ndf{0};                         ///< Number of wires minus 6
    std::vector<int> sides;             ///< Per wire, the side of the track (sign of the distance of closest approach)
    int iterations{0};                  ///< Iterations done
    int converged{0};                   ///< Number of starts whose fit converged
    /// Largest |t difference| between this fit and a fit from another start with a chi2 at most ambiguity_chi2
    /// larger: the left-right ambiguity of the time [ns]; 0 without such a fit
    double ambiguity{0.};
  };

  /**
   * @brief Fit the state of a seed to the TDC of its wires, with the measurement model of the Kalman fit.
   *
   * For a crossing time t on the seed plane, the expected TDC of a wire is the one of
   * sand::tracker::kalman::wire_time() on the state propagated to the plane of the wire, at beta = 1 (a massless
   * particle hypothesis: the time of flight along the seed is its length over c):
   *
   *     TDC = t - tof + L / v_w + |d| / v_d + t0_offset
   *
   * with the side of each wire the sign of its distance d. Solved for t, each wire gives its time
   * t_i = TDC_i - (prediction at t = 0); their mean is the time of the seed for a fixed geometry. The positions of the
   * station points are known to a few millimetres only, which is 20 ns per millimetre of drift distance: the state
   * and the time are therefore fitted together, by Gauss-Newton iterations on the six parameters, with the sides
   * updated at each iteration and a weak prior on the initial state (none on t). The first time of each start is the
   * median of its t_i.
   *
   * The time is degenerate with a shift of the track across the wires when the track passes all its wires on the same
   * side, and the chi2 can have several minima, one per pattern of sides. The fit is therefore started from the
   * initial state moved by each of cfg.start_offsets along shift, and the fit of smallest chi2 is kept; the largest
   * time difference with a fit whose chi2 is at most cfg.ambiguity_chi2 larger is reported as its ambiguity.
   *
   * @param initial The initial state on the seed plane (circle_state()); its T is not used
   * @param wires   The hits of the seed, one per wire
   * @param kfs     Session of the Kalman engine: field-only propagation (session::propagate_in_field(), hypothesis
   *                sand::tracker::kalman::s_seed_time_hypothesis) and the calibration (velocities, offset, and the time
   *                resolution, the error of a TDC)
   * @param cfg     Settings
   * @param shift   Unit vector (x, y) of the starting offsets: the bending coordinate, across the wires
   * @return The fit, with the covariance of the parameters, the inverse of the normal matrix at the fitted state; not
   *         ok if the fits from all the starts failed (a propagation fails, the normal matrix cannot be inverted, no
   *         convergence in cfg.max_iterations), with the reason of the first
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  fit_result fit_seed(const sand::tracker::kalman::state& initial, const std::vector<seed_hit>& wires,
                      sand::tracker::kalman::session& kfs, const fit_config& cfg, const std::array<double, 2>& shift);

} // namespace sand::tracker::seeding
