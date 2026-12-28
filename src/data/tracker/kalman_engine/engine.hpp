#pragma once

#include <kalman_engine/kalman/daf.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

/**
 * @file engine.hpp
 * @brief Complex data object with the settings of the tracker Kalman filter for a job.
 */

namespace sand::tracker::kalman {

  /**
   * \class sand::tracker::kalman::engine
   *
   * \brief Settings of the tracker Kalman filter for a job: the step of the propagation and the settings of the
   * deterministic annealing filter.
   *
   * It is a global, so that every module of the job has the same settings. The other inputs of a fit have their own
   * globals: the field is in sand::geoinfo, the material in sand::tracker::tracker_material and the constants of the
   * wires in sand::tracker::tracker_calibration. The modules put them together in a sand::tracker::kalman::fit_setup:
   *
   * \code{.cpp}
   * auto const& engine = instance<sand::tracker::kalman::engine>();
   * sand::tracker::kalman::fit_setup const setup{
   *     {instance<sand::geoinfo>().field(), instance<sand::tracker::tracker_material>().model(), engine.max_step()},
   *     engine.daf_settings()};
   * auto const outcome = daf_fit(track, seed, setup);
   * \endcode
   *
   * \par Configuration
   * Key `"sand::tracker::kalman::engine"` in the `"globals"` section of the job.
   *
   * | Parameter Name                | Type       | Unit  | Description                                                    |
   * |-------------------------------|------------|-------|----------------------------------------------------------------|
   * | `max_step`                    | `double`   | mm    | Maximum Runge-Kutta step.                                      |
   * | `daf.temperatures`            | `double[]` |       | Annealing schedule of the DAF, one pass per temperature.       |
   * | `daf.chi2_cut`                | `double`   |       | Cutoff chi2 of the DAF weights.                                |
   * | `daf.max_iterations`          | `int`      |       | Maximum number of extra DAF passes at T = 1.                   |
   * | `daf.convergence_threshold`   | `double`   |       | Largest change of a weight at convergence.                     |
   * | `daf.min_weight`              | `double`   |       | Candidates with a weight not above it are left out.            |
   * | `daf.anneal_variance`         | `bool`     |       | Update with variance T V / w (false: V / w).                   |
   * | `daf.initial_weights`         | `string`   |       | Weights of the first pass: `"equal"` or `"prediction"`.        |
   * | `daf.final_prior_scale`       | `double`   |       | Seed covariance factor of the final pass (1: no final pass).   |
   *
   * Every key is required: every tunable parameter comes from the configuration, and neither the engine nor
   * daf_config has default values.
   * Step, temperatures, cutoff, convergence threshold must be positive,
   * max_iterations a non-negative integer, min_weight in [0, 1), final_prior_scale at least 1 and anneal_variance a
   * boolean (check(const daf_config&)). A missing key, a value of the wrong type or out of its range, and an unknown
   * key throw std::invalid_argument, with a message that names the engine and the key.
   *
   * Example:
   * \code{.json}
   * "globals" : {
   *   "sand::root_tgeomanager" : { "geometry" : "..." },
   *   "sand::geoinfo" : { "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] } },
   *   "sand::material_table" : {},
   *   "sand::particle_table" : { "extra_table" : "particle_table/light_nuclei.json" },
   *   "sand::tracker::tracker_calibration" : {
   *     "drift_velocity" : 0.05, "wire_velocity" : 200.0, "time_resolution" : 3.5, "t0" : 0.0
   *   },
   *   "sand::tracker::tracker_material" : { "type" : "map" },
   *   "sand::tracker::kalman::engine" : {
   *     "max_step" : 50.0,
   *     "daf" : { "temperatures" : [81, 81, 9, 4, 1, 1], "chi2_cut" : 9.0, "max_iterations" : 10,
   *               "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
   *               "initial_weights" : "equal", "final_prior_scale" : 1e4 }
   *   }
   * }
   * \endcode
   *
   * sand::particle_table is needed only by the modules that choose the particle of a fit; the extra table only for the
   * light nuclei. sand::material_table is needed only with the material "map".
   *
   * See docs/kalman/usage.md, section "The fit".
   */
  class engine : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Read and check the settings (see the table above).
     * @throws std::invalid_argument on an invalid configuration
     */
    explicit engine(const ufw::config& cfg);

    /// Maximum Runge-Kutta step of the propagations [mm]
    double max_step() const { return m_max_step; }
    /// Settings of the deterministic annealing filter
    const daf_config& daf_settings() const { return m_daf; }

   private:
    double m_max_step; ///< Maximum Runge-Kutta step [mm]
    daf_config m_daf;  ///< Settings of the deterministic annealing filter
  };

} // namespace sand::tracker::kalman

UFW_DECLARE_COMPLEX_DATA(sand::tracker::kalman::engine);
