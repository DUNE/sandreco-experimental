#pragma once

#include "seeding_utilities.hpp"

#include <common/timerange.h>
#include <geoinfo/tracker_info.hpp>
#include <kalman/session.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

/**
 * @file triplet_seeding.hpp
 * @brief The seed finder of the tracker as one function on the hits of a time window: its settings, the stations of
 *        the geometry in z order, and build_seeds(), which chains the steps of seeding_utilities.hpp (groups, station
 *        points, triplets, time fit, quality, covariance).
 *
 * The global sand::tracker::seeding::seed_builder (seed_builder.hpp) holds the settings and the layout of the job and
 * calls build_seeds(); the module sand::tracker::seed_finder and the reseeding of the track finder
 * (sand::tracker::tracker_track_finder) both use it: one code and one configuration for both, so that the seeds of the
 * reseeding are those that the seed finder would make on the same hits. See docs/tracker/pattern_recognition.md,
 * sections "Seeds" and "Track finding".
 */

namespace sand::tracker::seeding {

  /// Value of a count setting (std::size_t) that is not set: 0, below the range of every count setting (all are >= 1)
  inline constexpr std::size_t s_unset_count = 0;

  /**
   * @brief Settings of the seed building: the configuration of the global sand::tracker::seeding::seed_builder.
   *
   * No defaults: every member comes from a key of the configuration, read by the builder. The reference value of each
   * key, its unit and its justification are in the Configuration section of sand::tracker::seeding::seed_builder.
   * Until set, a floating-point member is NaN, an integer one s_unset_int or s_unset_count and fit.start_offsets
   * empty, so that a key forgotten in the reading code fails check(); unique_points, a boolean, has no such value.
   */
  struct pipeline_settings {
    point_config points;     ///< Keys points.max_chi2 and points.min_crossing
    triplet_config triplets; ///< Keys triplets.max_slope, triplets.max_line_chi2 and triplets.max_gap
    /// Key bending_frame.min_sin: least sine of the angle of the field with z, in (0, 1]
    double bending_min_sin{s_nan};
    /// Keys fit.max_iterations, fit.convergence, fit.prior_position, fit.prior_slope, fit.prior_qop,
    /// fit.start_offsets and fit.ambiguity_chi2
    fit_config fit;
    std::size_t min_wires{s_unset_count}; ///< Key min_wires: least number of wires of a seed, >= 7 (ndf >= 1)
    double max_chi2_ndf{s_nan};           ///< Key max_chi2_ndf: largest chi2 / ndf of kalman::seed_quality(), > 0
    double min_momentum{s_nan};           ///< Key min_momentum: least momentum of a seed [MeV], > 0
    double window_tolerance{s_nan};       ///< Key window_tolerance: largest time outside the window [ns], >= 0
    bool unique_points;                   ///< Key unique_points: a station point is in at most one seed
    double sigma_x{s_nan};                ///< Key covariance.sigma_x: standard deviation of x [mm], > 0
    double sigma_y{s_nan};                ///< Key covariance.sigma_y: standard deviation of y [mm], > 0
    double sigma_tx{s_nan};               ///< Key covariance.sigma_tx: standard deviation of tx, > 0
    double sigma_ty{s_nan};               ///< Key covariance.sigma_ty: standard deviation of ty, > 0
    double sigma_qop_relative{s_nan};     ///< Key covariance.sigma_qop_relative: scattering term of q/p, / |q/p|, > 0
    double sigma_qop_min{s_nan}; ///< Key covariance.sigma_qop_min: least standard deviation of q/p [1/MeV], > 0
  };

  /**
   * @brief Check the settings of the seed building: every member set, finite and in its range (the ranges of the
   *        Configuration section of sand::tracker::seeding::seed_builder).
   * @return The first problem, naming the key of the builder, or nothing if the settings are valid
   */
  std::optional<std::string> check(const pipeline_settings& s);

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

  /// Counters of build_seeds(), summed over the calls that share them
  struct build_counters {
    /// Fitted triplets dropped because kalman::seed_quality() failed (a failure that depends on the data, such as a
    /// propagation of the fitted state to the plane of a wire that fails)
    std::size_t quality_failed{0};
  };

  /**
   * @brief The seeds of a set of hits of one time window: the algorithm of sand::tracker::seed_finder.
   *
   * The steps (docs/tracker/pattern_recognition.md, section "Seeds"): groups of adjacent wires, station points,
   * triplets from the most downstream station, the time fit of each triplet (fit_seed()), the quality of the seed
   * (kalman::seed_quality()) and its cuts, the selection of the best triplet per point and of the seeds of a station
   * by chi2 / ndf, and the covariance. The order and the values depend on the hits only: by station from
   * downstream, then by chi2 / ndf, then by point.
   *
   * @param hits     The `tracker_hits` store
   * @param keys     The hits to seed from: the hits of the window (sand::tracker::hits_per_window()), or a subset
   *                 (the free hits of the track finder), in any order
   * @param window   Index of the window, stored in the seeds
   * @param range    The window, for the time cut of the seeds
   * @param tracker  The tracker of sand::geoinfo
   * @param layout   The stations of that tracker
   * @param probe    Field probe, for the bending frame of each triplet
   * @param kfs      Session of the Kalman engine: propagation and calibration of the time fit and of seed_quality()
   * @param settings Settings
   * @param counters Incremented for each fitted triplet dropped because kalman::seed_quality() failed (logged with
   *                 UFW_DEBUG and its reason)
   * @return The seeds, with their chi2 and ndf from kalman::seed_quality(), whose status is ok for every seed
   * @pre settings passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws ufw::exception if the wire of a hit is not in the stations of the layout
   */
  std::vector<seed> build_seeds(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                std::size_t window, const reco::timerange& range,
                                const sand::geoinfo::tracker_info& tracker, const station_layout& layout,
                                sand::field_probe& probe, sand::tracker::kalman::session& kfs,
                                const pipeline_settings& settings, build_counters& counters);

} // namespace sand::tracker::seeding
