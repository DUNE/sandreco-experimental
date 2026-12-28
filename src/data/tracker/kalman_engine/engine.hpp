#pragma once

#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/kalman/measurement.hpp>
#include <kalman_engine/kalman/propagator.hpp>
#include <kalman_engine/kalman/session.hpp>

#include <magnetic_field/magnetic_field.hpp>
#include <material/material_model.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

/**
 * @file engine.hpp
 * @brief Complex data object holding the configuration of the tracker Kalman filter for a job. Part of the engine
 *        layer (sand_tracker_kalman_engine).
 */

namespace sand::tracker::kalman {

  /**
   * \class sand::tracker::kalman::engine
   *
   * \brief Configuration of the tracker Kalman filter for a job: propagation settings,
   * settings of the deterministic annealing filter, and references to the field and the material of the job. It makes
   * the sessions that do the work.
   *
   * The seeder, the combinatorial track finder, the fit and smoother and the vertex fit all need the same field,
   * calibration and propagation settings. The engine is a global, unique complex data object, so it is built once
   * per job from the "globals" section of the configuration and every module sees the same instance.
   *
   * \par Immutable
   * The engine is not modified after construction, so many modules and threads can read it at the same time. The
   * operations that need the field, the material or the calibration, propagate() and fit() among them, are done by a
   * sand::tracker::kalman::session: the engine neither propagates nor fits. make_session() makes one; each module keeps
   * its own session, one per thread, as a member:
   *
   * \code{.cpp}
   * sand::tracker::kalman::session m_kf; // a member of the process, unbound
   * ...
   * if (!m_kf) {
   *   m_kf = instance<sand::tracker::kalman::engine>().make_session();
   * }
   * auto const hyp  = hypothesis_from_pdg(instance<sand::particle_table>(), 13); // kalman_bridge/hypothesis.hpp
   * auto const prop = m_kf.propagate(current, w.z(), hyp);
   * \endcode
   *
   * \par Field
   * The field is the one of sand::geoinfo, configured by its "field_model" key; the engine has no field of its own and
   * keeps a pointer to it. The constructor gets sand::geoinfo from the context, so the job needs both in "globals".
   * Without a field in sand::geoinfo the construction fails, with a message that says to configure it.
   *
   * \par Calibration
   * The sessions get the constants of one wire of sand::tracker::tracker_calibration, which are those of every wire.
   *
   * \par Material
   * The sessions use the material of sand::tracker::tracker_material.
   *
   * \par Configuration
   * Key `"sand::tracker::kalman::engine"` in the `"globals"` section of the job.
   *
   * | Parameter Name                | Type       | Unit  | Description                                                    |
   * |-------------------------------|------------|-------|----------------------------------------------------------------|
   * | `propagator.max_step`         | `double`   | mm    | Maximum Runge-Kutta step.                                      |
   * | `propagator.max_slope`        | `double`   |       | Propagation fails if \|tx\| or \|ty\| exceed it.               |
   * | `daf.temperatures`            | `double[]` |       | Annealing schedule of the DAF, one pass per temperature.       |
   * | `daf.chi2_cut`                | `double`   |       | Cutoff chi2 of the DAF weights.                                |
   * | `daf.max_iterations`          | `int`      |       | Maximum number of extra DAF passes at T = 1.                   |
   * | `daf.convergence_threshold`   | `double`   |       | Largest change of a weight at convergence.                     |
   * | `daf.min_weight`              | `double`   |       | Candidates with a weight not above it are left out.            |
   * | `daf.anneal_variance`         | `bool`     |       | Update with variance T V / w (false: V / w).                   |
   * | `daf.initial_weights`         | `string`   |       | Weights of the first pass: `"equal"` or `"prediction"`.        |
   * | `daf.final_prior_scale`       | `double`   |       | Seed covariance factor of the final pass (1: no final pass).   |
   *
   * Every key is required: every tunable parameter comes from the configuration, and neither the engine nor the
   * structs propagator_config and daf_config have default values (their members start not set).
   * Step, slope, temperatures, cutoff, convergence threshold must be positive,
   * max_iterations a non-negative integer, min_weight in [0, 1), final_prior_scale at least 1 and anneal_variance a
   * boolean (check(const propagator_config&), check(const daf_config&)). Unknown keys are rejected, so that a misspelt
   * key is not silently ignored. A `"field"` key is unknown too: the field is configured by the `"field_model"` key of
   * sand::geoinfo. A missing key, a value of the wrong type or out of its range, and an unknown key
   * throw std::invalid_argument, with a message that names the engine and the key. A sand::geoinfo without field
   * throws sand::geoinfo::field_not_configured.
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
   *   "sand::tracker::tracker_material" : { "type" : "stations" },
   *   "sand::tracker::kalman::engine" : {
   *     "propagator" : { "max_step" : 50.0, "max_slope" : 1000.0 },
   *     "daf" : { "temperatures" : [81, 81, 9, 4, 1, 1], "chi2_cut" : 9.0, "max_iterations" : 10,
   *               "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
   *               "initial_weights" : "equal", "final_prior_scale" : 1e4 }
   *   }
   * }
   * \endcode
   *
   * sand::particle_table is needed only by the modules that call hypothesis_from_pdg(); the extra table only for the
   * light nuclei. sand::material_table is needed only with the material "stations".
   *
   * See docs/kalman/usage.md, section "Engine and session".
   */
  class engine : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the engine from its configuration (see the table above), with the field of sand::geoinfo.
     * @throws std::invalid_argument on an invalid configuration
     * @throws sand::geoinfo::field_not_configured if sand::geoinfo has no field
     */
    explicit engine(const ufw::config&);
    ~engine();

    engine(const engine&)             = delete;
    engine& operator= (const engine&) = delete;

    /// Runge-Kutta settings of the sessions
    const propagator_config& propagator_settings() const { return m_propagator; }
    /// Settings of the deterministic annealing filter of the sessions
    const daf_config& daf_settings() const { return m_daf; }

    /**
     * @brief A new session, with the field and the material of the job and copies of the calibration and of the
     * settings of the engine.
     *
     * The session must not outlive the globals of the job.
     */
    session make_session() const;

   private:
    const sand::magnetic_field* m_field;                     ///< Field of sand::geoinfo, not owned
    const sand::material_model* m_material;                  ///< Material of sand::tracker::tracker_material, not owned
    wire_calibration m_calibration; ///< Constants of the sessions, of sand::tracker::tracker_calibration
    propagator_config m_propagator;                          ///< Runge-Kutta settings
    daf_config m_daf;                                        ///< Settings of the deterministic annealing filter
  };

} // namespace sand::tracker::kalman

UFW_DECLARE_COMPLEX_DATA(sand::tracker::kalman::engine);
