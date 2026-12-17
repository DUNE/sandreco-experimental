#pragma once

#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <array>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

/**
 * @file seeding_utilities.hpp
 * @brief The parts of the seed finder of the tracker that do not depend on how the seeds are found: the stations of
 *        the geometry in z order, the hits as the seeders see them, the groups of adjacent wires, the station points,
 *        the bending frame of the field, the time window, and the fit of the TDC of the wires of a seed that refines
 *        its state and gives its time.
 *
 * A seeder starts from these: the triplets of stations of sand::tracker::seeding::triplets (triplet_seeding.hpp) are
 * the seeder of the job, through the global sand::tracker::seeding::seed_builder (seed_builder.hpp). Nothing here
 * depends on triplets of stations: the fit of a seed starts from any state on the seed plane. The steps are checked
 * on their own by the standalone test tracker_seeding_utilities on constructed wires. Only station_layout reads
 * sand::geoinfo; nothing reads the Monte Carlo truth. See docs/tracker/pattern_recognition.md, section "Seeds".
 */

/**
 * @namespace sand::tracker::seeding
 * @brief The seed building of the tracker (library sand_tracker_seeding): the parts common to the seeders
 *        (seeding_utilities.hpp), one namespace per seeder (sand::tracker::seeding::triplets, triplet_seeding.hpp),
 *        and the global sand::tracker::seeding::seed_builder (seed_builder.hpp) that runs the seeder of the job.
 */

namespace sand::tracker::seeding {

  /// A quiet NaN; also the value of a floating-point setting that is not set, which fails every range check
  inline constexpr double s_nan = std::numeric_limits<double>::quiet_NaN();

  /// Value of an integer setting that is not set: below the range of every integer setting (all are >= 0), so that a
  /// key forgotten in the reading code fails the check() of the settings
  inline constexpr int s_unset_int = -1;

  /// Value of a count setting (std::size_t) that is not set: 0, below the range of every count setting (all are >= 1)
  inline constexpr std::size_t s_unset_count = 0;

  /// Where a wire is: its station in z order, its view, its identifier
  struct wire_place {
    std::size_t station; ///< Position of its station in the stations ordered by z
    std::size_t view;    ///< View of the wire in its station
    std::size_t id;      ///< Identifier of the wire, in the order of the stations by z then of the geometry
  };

  /**
   * @brief The stations of the tracker ordered by z, the views of each station, and the place of each wire.
   *
   * The stations are ordered by the mean z of their wires (sand::geoinfo::tracker_info::stations() is not ordered by
   * z), equal z by index; the views of a station are the distinct directions of its wires, ordered by angle (two wires
   * are in the same view if their directions differ by less than s_same_direction).
   */
  class station_layout {
   public:
    /// Largest difference of the angles of two wires of the same view [rad]: wires of one view are parallel up to
    /// rounding (a tolerance, not a setting)
    static constexpr double s_same_direction = 1e-6;

    /// Empty layout
    station_layout() = default;

    /**
     * @brief The layout of a tracker.
     * @param tracker The tracker of sand::geoinfo; the layout keeps pointers to its wires, so it must not outlive it
     */
    explicit station_layout(const sand::geoinfo::tracker_info& tracker);

    /// Number of stations
    std::size_t stations() const { return m_stations; }

    /**
     * @brief The place of a wire.
     * @throws ufw::exception if the wire is not in a station of the tracker of the layout
     */
    const wire_place& place(const sand::geoinfo::tracker_info::wire& w) const;

   private:
    std::size_t m_stations{0};                                                         ///< Number of stations
    std::unordered_map<const sand::geoinfo::tracker_info::wire*, wire_place> m_places; ///< Place of each wire
  };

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
   * @param initial The initial state on the seed plane, from the seeder (the circle of a triplet,
   *                triplets::circle_state()); its T is not used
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

  /**
   * @brief Helpers of the check() functions of the settings of the seed library: internal to the library
   *        sand_tracker_seeding, not for use by other components.
   *
   * Each returns the problem of a setting as a message naming its key of sand::tracker::seeding::seed_builder, or
   * nothing. The comparisons are written so that NaN, the value of a setting that is not set, fails them.
   */
  namespace detail {

    /// The problem of a number that must be finite, above lower (at least lower if inclusive) and at most upper
    std::optional<std::string> number(std::string_view key, double v, double lower, bool inclusive,
                                      double upper = std::numeric_limits<double>::infinity());

    /// The problem of an integer that must be in [lower, upper]
    std::optional<std::string> integer(std::string_view key, long long v, long long lower,
                                       long long upper = std::numeric_limits<int>::max());

    /// The first problem of a list of checks, nothing if there is none
    std::optional<std::string> first(std::initializer_list<std::optional<std::string>> problems);

  } // namespace detail

} // namespace sand::tracker::seeding
