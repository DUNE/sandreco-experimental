#pragma once

#include "seeding.hpp"

#include <common/timerange.h>
#include <geoinfo/tracker_info.hpp>
#include <kalman/session.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>

#include <ufw/config.hpp>

#include <cstddef>
#include <string_view>
#include <unordered_map>
#include <vector>

/**
 * @file seed_pipeline.hpp
 * @brief The seed finder of the tracker as one function on the hits of a time window: its settings, the reading of
 *        the settings from a configuration, the stations of the geometry in z order, and build_seeds(), which chains
 *        the steps of seeding.hpp (groups, station points, triplets, time fit, quality, covariance).
 *
 * The global sand::tracker::seeding::seed_builder (seed_builder.hpp) holds the settings and the layout of the job and
 * calls build_seeds(); the module sand::tracker::seed_finder and the reseeding of the track finder
 * (sand::tracker::tracker_track_finder) both use it: one code and one configuration for both, so that the seeds of the
 * reseeding are those that the seed finder would make on the same hits. See docs/tracker/pattern_recognition.md,
 * sections "Seeds" and "Track finding".
 */

namespace sand::tracker::seeding {

  /**
   * @brief Settings of the seed finder, from the configuration (keys in parse_settings()).
   *
   * Every value here is the default of a configuration key; the comment of each says where it comes from (also in
   * docs/tracker/pattern_recognition.md, section "Seeds").
   */
  struct pipeline_settings {
    /// points.max_chi2 = 9: the 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom (two coordinates from
    /// three views). points.min_crossing = 0.05: a geometric scale, below sin(5 deg) = 0.087, the smallest angle
    /// between two views of the drift geometry, so that every pair of views of a station crosses, and above 0, so
    /// that parallel views do not
    point_config points{9.0, 0.05};
    /// triplets.max_slope = 2 (63 deg from z in the bending plane): hand-chosen, to be tuned with the seed
    /// validation (issue 189: particles above it have no seed). triplets.max_line_chi2 = 9: the 99.73% quantile of a
    /// chi2 with 1 degree of freedom (a line through three points). triplets.max_gap = 1: the design choice of issue
    /// 189 (three stations, at most one skipped); values above 1 are accepted but have not been studied
    triplet_config triplets{2.0, 9.0, 1};
    /// bending_frame.min_sin = 0.1: hand-chosen; the field must be at least about 6 deg from z for the stations to
    /// measure its curvature (the field of SAND is along x, sine 1)
    double bending_min_sin{0.1};
    /// fit.max_iterations = 10: hand-chosen, to be tuned with the seed validation. fit.convergence = 0.01 ns: a
    /// resolution scale, 1/350 of the 3.5 ns TDC resolution. fit.prior_position = 20 mm: a geometric scale, the wire
    /// pitch (a station point is known within a cell). fit.prior_slope = 0.5 and fit.prior_qop = 0.01 /MeV
    /// (100 MeV): hand-chosen, wide compared with the errors of the triplet (slopes 0.03, issue 189), to be tuned.
    /// fit.start_offsets = [0, -4, 4] mm: measured, issue 189 (seven starts gain at most 1.4 points within 5 ns on
    /// the guns). fit.ambiguity_chi2 = 4: the chi2 difference of 2 sigma on one parameter (the time)
    fit_config fit{10, 0.01, 20.0, 0.5, 0.01, {0., -4., 4.}, 4.};
    /// min_wires = 7: 6 parameters + 1, the least number for ndf >= 1 (also the lower bound of the key)
    std::size_t min_wires{7};
    /// max_chi2_ndf = 5: the 99.73% quantile (3 sigma) of chi2 / ndf at the typical ndf = 3 (4.7), cut on chi2 / ndf
    /// of kalman::seed_quality(); measured, issue 189: against 10, t within 5 ns +2 to +4 points and half the fakes,
    /// for 0 to 2 points of efficiency
    double max_chi2_ndf{5.};
    /// min_momentum = 20 MeV: hand-chosen, to be tuned with the seed validation
    double min_momentum{20.};
    /// window_tolerance = 10 ns: the margin of the spill slicer (issue 188), about 3 sigma of the TDC resolution
    double window_tolerance{10.};
    /// unique_points = true: hand-chosen (one seed per downstream station point), to be tuned with the validation
    bool unique_points{true};
    // The covariance of x, y, tx, ty, per coordinate, measured (issue 190) with the pulls of the matched seeds of the
    // seed validation (28 guns, single interactions, spills): with these values the core widths of the pulls are 0.76
    // to 1.25 (e- of 250 MeV up to 1.8 and protons of 100 MeV 1.4 in ty: the multiple scattering of low momenta, which
    // one fixed covariance does not follow), against 0.03 to 0.4 with one value of 5 mm for x and y and 0.1 for tx and
    // ty. x and tx are about ten times less precise than y and ty: the field is along x, the wires measure mainly y,
    // and x comes only from the stereo views at +-5 degrees (sigma_x about sigma_y / sin 5 degrees).
    /// covariance.sigma_x = 2 mm: measured (issue 190), the core of the x residual of the seeds is 1.6 to 2.5 mm
    double sigma_x{2.};
    /// covariance.sigma_y = 0.2 mm: measured (issue 190), the core of the y residual is 0.16 to 0.26 mm
    double sigma_y{0.2};
    /// covariance.sigma_tx = 0.03: measured (issue 190), the core of the tx residual is 0.024 to 0.055
    double sigma_tx{0.03};
    /// covariance.sigma_ty = 0.01: measured (issue 190), the core of the ty residual is 0.0076 to 0.016
    double sigma_ty{0.01};
    /// covariance.sigma_qop_relative = 0.5: measured, issue 189 (q/p pulls of core sigma 0.5 to 0.9 above 250 MeV)
    double sigma_qop_relative{0.5};
    /// covariance.sigma_qop_min = 1e-4 /MeV: hand-chosen, the q/p of 10 GeV, a floor for straight seeds
    double sigma_qop_min{1e-4};
  };

  /**
   * @brief The settings of the seed finder from a configuration block.
   *
   * The keys are those of the table of sand::tracker::seeding::seed_builder (points, triplets, bending_frame, fit,
   * min_wires, max_chi2_ndf, min_momentum, window_tolerance, unique_points, covariance); every key is optional and
   * takes the default of pipeline_settings.
   *
   * @param cfg The configuration of the global sand::tracker::seeding::seed_builder
   * @param who Name of the module (and group) for the messages
   * @throws std::invalid_argument if cfg is not an object, has an unknown key (also inside a group), or a value out of
   *         its range: min_wires below 7 (ndf >= 1 in kalman::seed_quality()), a non-positive chi2, ...
   */
  pipeline_settings parse_settings(const ufw::json& cfg, std::string_view who);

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
   * @throws ufw::exception if the wire of a hit is not in the stations of the layout
   */
  std::vector<seed> build_seeds(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys,
                                std::size_t window, const reco::timerange& range,
                                const sand::geoinfo::tracker_info& tracker, const station_layout& layout,
                                sand::field_probe& probe, sand::tracker::kalman::session& kfs,
                                const pipeline_settings& settings, build_counters& counters);

} // namespace sand::tracker::seeding
