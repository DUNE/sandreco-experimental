#pragma once

#include "seed_pipeline.hpp"

#include <common/data.h>
#include <common/timerange.h>
#include <kalman/session.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>

#include <ufw/config.hpp>

#include <cstddef>
#include <vector>

namespace sand {
  class geoinfo;
}

/**
 * @file seed_builder.hpp
 * @brief Complex data object holding the seed building of the tracker for a job: the settings of the seeds and the
 *        stations of the geometry. Part of the library sand_tracker_seeding.
 */

namespace sand::tracker::seeding {

  /// What seed_builder::build() returns: the seeds of one call and the counters of that call
  struct build_result {
    std::vector<seed> seeds; ///< The seeds, in the order of build_seeds()
    build_counters counters; ///< The counters of this call only; the caller sums them if it wants totals
  };

  /**
   * \class sand::tracker::seeding::seed_builder
   *
   * \brief The seed building of the tracker for a job: the settings of the seeds and the stations of the tracker in z
   * order. It builds the seeds of a time window from a set of hits, with the Kalman session of its caller.
   *
   * The module sand::tracker::seed_finder builds the seeds of each window from all its hits, and the reseeding of
   * sand::tracker::tracker_track_finder builds new seeds from the hits that no accepted track uses. Both must build
   * the seeds in the same way, so that the seeds of the reseeding are those that the seed finder would make on the
   * same hits. The builder is a global, unique complex data object: it is configured once per job, in the "globals"
   * section of the configuration, and both modules see the same instance, so the job has one configuration of the
   * seeds.
   *
   * \par Immutable
   * The builder is not modified after construction, so several modules and threads can use it at the same time, as
   * sand::tracker::kalman::engine. It holds no lookup state and no counter: build() binds its own field probe for
   * the call, takes the Kalman session of its caller (one per caller and per thread) and returns the counters of the
   * call, which the caller sums.
   *
   * \par Construction
   * The constructor reads the settings (seed_pipeline.hpp, pipeline_settings), then gets sand::geoinfo from the
   * context and builds the station layout of its tracker (station_layout). The job therefore needs sand::geoinfo in
   * "globals" too, with a field (the bending plane of each triplet comes from the field). As every global, the builder
   * is built at the first instance<>() of a module, in its first run(): an error of its configuration stops the job
   * there, before any event is processed.
   *
   * \par Configuration
   * Key `"sand::tracker::seeding::seed_builder"` in the `"globals"` section of the job. Every key is optional; unknown
   * keys, in the top level or in a group, are rejected with std::invalid_argument, as are values out of their range.
   * The reason of each default is in the documentation of pipeline_settings and in docs/tracker/pattern_recognition.md.
   *
   * | Name                            | Type    | Default    | Description                                           |
   * |---------------------------------|---------|------------|-------------------------------------------------------|
   * | `points.max_chi2`               | double  | 9          | Largest chi2 of the three views of a point, > 0       |
   * | `points.min_crossing`           | double  | 0.05       | Least \|sin\| of two crossing views, in (0, 1]        |
   * | `triplets.max_gap`              | integer | 1          | Stations that may be skipped in a triplet, >= 0       |
   * | `triplets.max_slope`            | double  | 2          | Largest slope of two points, bending plane, > 0       |
   * | `triplets.max_line_chi2`        | double  | 9          | Largest chi2 of the line, non-bending plane, > 0      |
   * | `bending_frame.min_sin`         | double  | 0.1        | Least sine of the angle of the field with z, in (0, 1]|
   * | `fit.max_iterations`            | integer | 10         | Largest number of iterations of the fit, >= 1         |
   * | `fit.convergence`               | double  | 0.01       | Change of the time that stops the fit [ns], > 0       |
   * | `fit.prior_position`            | double  | 20         | Prior of the fit on x and y [mm], > 0                 |
   * | `fit.prior_slope`               | double  | 0.5        | Prior of the fit on tx and ty, > 0                    |
   * | `fit.prior_qop`                 | double  | 0.01       | Prior of the fit on q/p [1/MeV], > 0                  |
   * | `fit.start_offsets`             | array   | [0, -4, 4] | Shifts of the starts of the fit [mm]; finite, nonempty|
   * | `fit.ambiguity_chi2`            | double  | 4          | chi2 above the best for an ambiguous start, >= 0      |
   * | `min_wires`                     | integer | 7          | Least number of wires of a seed, >= 7 (ndf >= 1)      |
   * | `max_chi2_ndf`                  | double  | 5          | Largest chi2 / ndf of seed_quality(), > 0             |
   * | `min_momentum`                  | double  | 20         | Least momentum of a seed [MeV], > 0                   |
   * | `window_tolerance`              | double  | 10         | Largest time outside the window [ns], >= 0            |
   * | `unique_points`                 | bool    | true       | A station point is in at most one seed                |
   * | `covariance.sigma_x`            | double  | 2          | Standard deviation of x [mm], > 0                     |
   * | `covariance.sigma_y`            | double  | 0.2        | Standard deviation of y [mm], > 0                     |
   * | `covariance.sigma_tx`           | double  | 0.03       | Standard deviation of tx, > 0                         |
   * | `covariance.sigma_ty`           | double  | 0.01       | Standard deviation of ty, > 0                         |
   * | `covariance.sigma_qop_relative` | double  | 0.5        | Scattering term of q/p, relative to \|q/p\|, > 0      |
   * | `covariance.sigma_qop_min`      | double  | 1e-4       | Least standard deviation of q/p [1/MeV], > 0          |
   *
   * See docs/tracker/pattern_recognition.md, section "Seeds", for the algorithm.
   */
  class seed_builder : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the seed builder from its configuration, with the tracker and the field of sand::geoinfo.
     * @throws std::invalid_argument on an invalid configuration
     * @throws ufw::exception if sand::geoinfo has no field
     */
    explicit seed_builder(const ufw::config& cfg);

    seed_builder(const seed_builder&)             = delete;
    seed_builder& operator= (const seed_builder&) = delete;

    /// The settings, as configured
    const pipeline_settings& settings() const { return m_settings; }

    /// The stations and views of the tracker of sand::geoinfo, by z, and the place of each wire
    const station_layout& layout() const { return m_layout; }

    /**
     * @brief The seeds of a set of hits of one time window: build_seeds() with the settings and the layout of the
     *        builder, a field probe of sand::geoinfo bound for this call, and the session of the caller.
     *
     * @param hits   The `tracker_hits` store
     * @param keys   The hits to seed from: those of the window (sand::tracker::hits_per_window()), or a subset (the
     *               free hits of the track finder), in any order
     * @param window Index of the window, stored in the seeds
     * @param range  The window, for the time cut of the seeds
     * @param kfs    Session of the Kalman engine of the caller: propagation and calibration of the time fit and of
     *               kalman::seed_quality()
     * @return The seeds and the counters of this call
     * @throws ufw::exception as build_seeds()
     */
    build_result build(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys, std::size_t window,
                       const reco::timerange& range, sand::tracker::kalman::session& kfs) const;

   private:
    pipeline_settings m_settings; ///< The settings
    const sand::geoinfo* m_geo;   ///< sand::geoinfo of the job, not owned: its tracker and its field
    station_layout m_layout;      ///< Stations of the tracker of m_geo
  };

} // namespace sand::tracker::seeding

UFW_DECLARE_COMPLEX_DATA(sand::tracker::seeding::seed_builder);
