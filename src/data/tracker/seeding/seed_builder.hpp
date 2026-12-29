#pragma once

#include <common/data.h>
#include <common/timerange.h>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker/wire_hit.h>
#include <tracker/seed.h>

#include <ufw/config.hpp>

#include <cstddef>
#include <memory>
#include <vector>

namespace sand {
  class geoinfo;
}

namespace sand::tracker::kalman {
  struct propagation_setup;
}

namespace sand::tracker::seeding::triplets {
  struct triplet_settings;
}

/**
 * @file seed_builder.hpp
 * @brief Complex data object holding the seed building of the tracker for a job: the settings of the seeds and the
 *        stations of the geometry. Part of the library sand_tracker_seeding.
 */

/**
 * @namespace sand::tracker::seeding
 * @brief The seed building of the tracker (library sand_tracker_seeding): the parts common to the seeders
 *        (utilities/), one namespace per seeder (sand::tracker::seeding::triplets, triplet_seeding.hpp),
 *        and the global sand::tracker::seeding::seed_builder (seed_builder.hpp) that runs the seeder of the job.
 */

namespace sand::tracker::seeding {

  /// What seed_builder::build() returns: the seeds of one call and the counter of that call
  struct build_result {
    std::vector<seed> seeds; ///< The seeds, in the order of triplets::build_triplet_seeds()
    /// Fitted triplets of this call only dropped because seeding::seed_quality() failed (a failure that depends on the
    /// data); the caller sums them if it wants totals
    std::size_t quality_failed{0};
  };

  /**
   * \class sand::tracker::seeding::seed_builder
   *
   * \brief The seed building of the tracker for a job: the settings of the seeds and the stations of the tracker in z
   * order. It builds the seeds of a time window from a set of hits.
   *
   * The module sand::tracker::seed_finder builds the seeds of each window from all its hits, and the reseeding of
   * sand::tracker::track_finder builds new seeds from the hits that no accepted track uses. Both must build
   * the seeds in the same way, so that the seeds of the reseeding are those that the seed finder would make on the
   * same hits. The builder is a global, unique complex data object: it is configured once per job, in the "globals"
   * section of the configuration, and both modules see the same instance, so the job has one configuration of the
   * seeds.
   *
   * \par Immutable
   * The builder is not modified after construction, so several modules and threads can use it at the same time, as
   * sand::tracker::kalman::engine. It holds no counter: build() returns the number of seeds of the call dropped by
   * seed_quality(), which the caller sums.
   *
   * \par Construction
   * The constructor reads the settings (triplet_seeding.hpp, triplets::triplet_settings), then gets from the
   * context sand::geoinfo, whose tracker gives the station, the view and the index of each wire (place()),
   * sand::tracker::tracker_calibration and sand::tracker::kalman::engine. The job therefore needs the three in
   * "globals" too, sand::geoinfo with a field (the bending plane of each triplet comes from the field). A global is
   * built at the first instance<>() of a module; sand::tracker::seed_finder and sand::tracker::track_finder ask for the
   * builder in their configure(), so that an error of its configuration stops the job at configuration (ufw adds the
   * name of the module that asked for it).
   *
   * \par Configuration
   * Key `"sand::tracker::seeding::seed_builder"` in the `"globals"` section of the job. Any job with
   * sand::tracker::seed_finder or sand::tracker::track_finder must list it, with every key.
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the builder and the key. The reference values are
   * those of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                            | Type       | Unit     | Range     | Description                               |
   * |---------------------------------|------------|----------|-----------|-------------------------------------------|
   * | `points.max_chi2`               | `double`   |          | > 0       | Largest chi2 of the views of a point      |
   * | `points.min_crossing`           | `double`   |          | (0, 1]    | Least \|sin\| of the angle of two views   |
   * | `triplets.max_gap`              | `int`      | stations | >= 0      | Stations skipped at most in a triplet     |
   * | `triplets.max_slope`            | `double`   |          | > 0       | Largest \|dv/dw\| between two points      |
   * | `triplets.max_line_chi2`        | `double`   |          | > 0       | Largest chi2 of the line (non-bending)    |
   * | `bending_frame.min_sin`         | `double`   |          | (0, 1]    | Least sine of the field angle with z      |
   * | `fit.max_iterations`            | `int`      |          | >= 1      | Largest number of Gauss-Newton iterations |
   * | `fit.convergence`               | `double`   | ns       | > 0       | Stop when the time changes by less        |
   * | `fit.prior_position`            | `double`   | mm       | > 0       | Prior on x and y of the initial state     |
   * | `fit.prior_slope`               | `double`   |          | > 0       | Prior on tx and ty                        |
   * | `fit.prior_qop`                 | `double`   | 1/MeV    | > 0       | Prior on q/p                              |
   * | `fit.start_offsets`             | `double[]` | mm       | not empty | Fit starts along the bending direction    |
   * | `fit.ambiguity_chi2`            | `double`   |          | >= 0      | chi2 margin of an ambiguous start         |
   * | `min_wires`                     | `int`      | wires    | >= 7      | Least wires of a seed (ndf >= 1)          |
   * | `max_chi2_ndf`                  | `double`   |          | > 0       | Largest chi2 / ndf of seed_quality()      |
   * | `min_momentum`                  | `double`   | MeV      | > 0       | Least momentum of a seed                  |
   * | `window_tolerance`              | `double`   | ns       | >= 0      | Largest time of a seed outside its window |
   * | `unique_points`                 | `bool`     |          |           | A station point is in at most one seed    |
   * | `covariance.sigma_x`            | `double`   | mm       | > 0       | Standard deviation of x                   |
   * | `covariance.sigma_y`            | `double`   | mm       | > 0       | Standard deviation of y                   |
   * | `covariance.sigma_tx`           | `double`   |          | > 0       | Standard deviation of tx                  |
   * | `covariance.sigma_ty`           | `double`   |          | > 0       | Standard deviation of ty                  |
   * | `covariance.sigma_qop_relative` | `double`   |          | > 0       | Scattering term of q/p, / \|q/p\|         |
   * | `covariance.sigma_qop_min`      | `double`   | 1/MeV    | > 0       | Least standard deviation of q/p           |
   *
   * Every number must be finite.
   *
   * Reference values:
   *
   * | Name                            | Reference        | Justification                                              |
   * |---------------------------------|------------------|------------------------------------------------------------|
   * | `points.max_chi2`               | 9.0              | chi2 quantile, 3 sigma, 1 dof (1)                          |
   * | `points.min_crossing`           | 0.05             | Geometric scale: below sin 5 deg (2)                       |
   * | `triplets.max_gap`              | 1                | Design choice, issue 189 (3)                               |
   * | `triplets.max_slope`            | 2.0              | Hand-chosen (63 deg), to be tuned (4)                      |
   * | `triplets.max_line_chi2`        | 9.0              | chi2 quantile, 3 sigma, 1 dof (5)                          |
   * | `bending_frame.min_sin`         | 0.1              | Hand-chosen: field 6 deg from z (6)                        |
   * | `fit.max_iterations`            | 10               | Hand-chosen, to be tuned with the seed validation.         |
   * | `fit.convergence`               | 0.01             | Resolution scale: 1/350 of the 3.5 ns time resolution.     |
   * | `fit.prior_position`            | 20.0             | Geometric scale: the wire pitch (7)                        |
   * | `fit.prior_slope`               | 0.5              | Hand-chosen, wide, to be tuned (8)                         |
   * | `fit.prior_qop`                 | 0.01             | Hand-chosen (100 MeV), to be tuned (9)                     |
   * | `fit.start_offsets`             | [0.0, -4.0, 4.0] | Measured, issue 189 (10)                                   |
   * | `fit.ambiguity_chi2`            | 4.0              | The chi2 difference of 2 sigma on one parameter, the time. |
   * | `min_wires`                     | 7                | 6 parameters + 1: ndf >= 1 (11)                            |
   * | `max_chi2_ndf`                  | 5.0              | chi2 quantile; measured, issue 189 (12)                    |
   * | `min_momentum`                  | 20.0             | Hand-chosen, to be tuned with the seed validation.         |
   * | `window_tolerance`              | 10.0             | Margin of the spill slicer (13)                            |
   * | `unique_points`                 | true             | Hand-chosen, to be tuned (14)                              |
   * | `covariance.sigma_x`            | 2.0              | Measured, issue 190 (15)                                   |
   * | `covariance.sigma_y`            | 0.2              | Measured, issue 190 (16)                                   |
   * | `covariance.sigma_tx`           | 0.03             | Measured, issue 190 (17)                                   |
   * | `covariance.sigma_ty`           | 0.01             | Measured, issue 190 (18)                                   |
   * | `covariance.sigma_qop_relative` | 0.5              | Measured, issue 189 (19)                                   |
   * | `covariance.sigma_qop_min`      | 0.0001           | Hand-chosen: q/p of 10 GeV (20)                            |
   *
   * (1) The 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom: two coordinates from three views.
   *
   * (2) Geometric scale: below sin 5 deg = 0.087, the smallest angle between two views of the drift geometry, so that
   * every pair of views of a station crosses, and above 0, so that parallel views do not.
   *
   * (3) Design choice of issue 189: three stations, at most one skipped. Values above 1 are accepted but have not been
   * studied.
   *
   * (4) Hand-chosen (63 deg from z in the bending plane), to be tuned with the seed validation: particles above it have
   * no seed (issue 189).
   *
   * (5) The 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom: a line through three points.
   *
   * (6) Hand-chosen: the field must be at least about 6 deg from z for the stations to measure its curvature (a field
   * along z bends in xy). The field of SAND is along x, sine 1.
   *
   * (7) Geometric scale: the wire pitch; a station point is known within a cell.
   *
   * (8) Hand-chosen, wide against the slope errors of a triplet (0.03, issue 189), to be tuned.
   *
   * (9) Hand-chosen (the q/p of 100 MeV), wide against the errors of a triplet, to be tuned.
   *
   * (10) Measured, issue 189: seven starts gain at most 1.4 points of seeds with a time within 5 ns on the particle
   * guns.
   *
   * (11) 6 parameters + 1: the least number of wires for ndf >= 1 in seeding::seed_quality(), also the least value
   * accepted.
   *
   * (12) The 99.73% quantile (3 sigma) of chi2 / ndf at the typical ndf = 3 (4.7). Measured, issue 189: against 10, +2
   * to +4 points of seeds with a time within 5 ns and half the fakes, for 0 to 2 points of efficiency
   * (docs/tracker/pattern_recognition.md, section "Seeds", "Validation").
   *
   * (13) The margin of the spill slicer (issue 188), about 3 sigma of the 3.5 ns time resolution.
   *
   * (14) Hand-chosen (one seed per downstream station point), to be tuned with the seed validation.
   *
   * (15) Measured, issue 190: the core of the x residual of the matched seeds is 1.6 to 2.5 mm, and with this value the
   * core width of the x pulls is 0.79 to 1.25 (28 guns, single interactions, spills). x is about ten times less precise
   * than y: the wires measure mainly y, x only through the stereo views at +-5 deg. With one value of 5 mm for x and y
   * and 0.1 for tx and ty, as before issue 190, the core widths of the pulls were 0.03 to 0.4.
   *
   * (16) Measured, issue 190: the core of the y residual of the matched seeds is 0.16 to 0.26 mm; core width of the y
   * pulls 0.79 to 1.30.
   *
   * (17) Measured, issue 190: the core of the tx residual of the matched seeds is 0.024 to 0.055; core width of the tx
   * pulls 0.81 to 1.23 (e- of 250 MeV 1.82: the multiple scattering of low momenta, which one fixed covariance does not
   * follow).
   *
   * (18) Measured, issue 190: the core of the ty residual of the matched seeds is 0.0076 to 0.016; core width of the ty
   * pulls 0.76 to 1.41 (e- of 250 MeV 1.62).
   *
   * (19) Measured, issue 189: q/p pulls of core sigma 0.5 to 0.9 above 250 MeV. The term covers the multiple
   * scattering, which the time fit does not model; relative to \|q/p\|.
   *
   * (20) Hand-chosen: the q/p of 10 GeV, a floor for straight seeds.
   *
   * See docs/tracker/pattern_recognition.md, section "Seeds", for the algorithm.
   */
  class seed_builder : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the seed builder from its configuration, with the tracker of sand::geoinfo, the
     *        calibration of sand::tracker::tracker_calibration, and the field and the step of
     *        sand::tracker::tracker_kalman.
     * @throws std::invalid_argument on an invalid configuration
     * @throws sand::geoinfo::field_not_configured if sand::geoinfo has no field
     */
    explicit seed_builder(const ufw::config& cfg);

    seed_builder(const seed_builder&)             = delete;
    seed_builder& operator= (const seed_builder&) = delete;

    /// Defined in the .cpp, where triplets::triplet_settings is complete
    ~seed_builder();

    /**
     * @brief The seeds of a set of hits of one time window: triplets::build_triplet_seeds() with the settings of
     *        the builder, on the wires and in the field of sand::geoinfo.
     *
     * @param hits   The `tracker_hits` store
     * @param keys   The hits to seed from: those of a slice (sand::tracker::spill_slice), or a subset (the
     *               free hits of the track finder), in any order
     * @param window Index of the slice in the slices of the spill, stored in the seeds
     * @param range  The interval of the slice, for the time cut of the seeds
     * @return The seeds and the number of seeds of this call dropped by seed_quality()
     * @throws ufw::exception if the channel of a hit has no wire in the tracker
     */
    build_result build(const tracker_hits& hits, const std::vector<tracker_hits_index>& keys, std::size_t window,
                       const reco::timerange& range) const;

   private:
    /// The settings, behind a pointer so that this header does not include triplet_seeding.hpp (rule 11 of
    /// docs/tracker/architecture.md): the users of the global see neither the seeder nor its settings
    std::unique_ptr<const triplets::triplet_settings> m_settings;
    const sand::geoinfo& m_geo;                              ///< Its tracker
    const sand::tracker::tracker_calibration& m_calibration; ///< The constants of the wires
    const kalman::propagation_setup& m_propagation;          ///< The field and the step of the propagations
  };

} // namespace sand::tracker::seeding

UFW_DECLARE_COMPLEX_DATA(sand::tracker::seeding::seed_builder);
