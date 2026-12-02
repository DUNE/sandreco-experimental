#pragma once

#include <kalman/daf.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>

#include <magnetic_field/magnetic_field.hpp>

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
   * \brief Configuration of the tracker Kalman filter for a job: reconstruction calibration, propagation settings,
   * settings of the deterministic annealing filter and a reference to the magnetic field of sand::geoinfo. It makes the
   * sessions that do the work.
   *
   * The seeder, the combinatorial track finder, the fit and smoother and the vertex fit all need the same field,
   * calibration and propagation settings. The engine is a global, unique complex data object, so it is built once
   * per job from the "globals" section of the configuration and every module sees the same instance.
   *
   * \par Immutable, no probes
   * The engine is not modified after construction, so many modules and threads can read it at the same time. For
   * this reason it holds no lookup state: no field probe (and, later, no material probe). The operations that need
   * the field or the calibration, propagate() and fit() among them, are done by a sand::tracker::kalman::session, which
   * holds its own probe and copies of the settings: the engine neither propagates nor fits. make_session() makes one;
   * each module keeps its own session, one per thread, as a member:
   *
   * \code{.cpp}
   * sand::tracker::kalman::session m_kf; // a member of the process, unbound
   * ...
   * if (!m_kf) {
   *   m_kf = instance<sand::tracker::kalman::engine>().make_session();
   * }
   * auto const hyp  = hypothesis_from_pdg(instance<sand::particle_table>(), 13); // kalman/hypothesis.hpp
   * auto const prop = m_kf.propagate(current, w.z(), hyp);
   * \endcode
   *
   * \par Field
   * The field is the one of sand::geoinfo, configured by its "field_model" key; the engine has no field of its own and
   * keeps a pointer to it. The constructor gets sand::geoinfo from the context, so the job needs both in "globals".
   * Without a field in sand::geoinfo the construction fails, with a message that says to configure it.
   *
   * \par Configuration
   * Key `"sand::tracker::kalman::engine"` in the `"globals"` section of the job.
   *
   * | Parameter Name                | Type       | Unit  | Description                                                    |
   * |-------------------------------|------------|-------|----------------------------------------------------------------|
   * | `calibration.drift_velocity`  | `double`   | mm/ns | Drift velocity assumed by the reconstruction.                  |
   * | `calibration.wire_velocity`   | `double`   | mm/ns | Signal propagation speed along the wire.                       |
   * | `calibration.time_resolution` | `double`   | ns    | Total resolution on the measured time (*).                     |
   * | `calibration.t0_offset`       | `double`   | ns    | Fixed electronics offset.                                      |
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
   * (*) TDC resolution plus the intrinsic spatial resolution divided by the drift velocity, in quadrature; its square
   * is the measurement variance of the time update. With the current fast digitizations, which smear only the TDC, it
   * equals their `sigma_tdc`. See reco_calibration::time_resolution.
   *
   * Every key is required: every tunable parameter comes from the configuration, and neither the engine nor the
   * structs reco_calibration, propagator_config and daf_config have default values. A missing key is an error that
   * names it. Velocities, resolution, step, slope, temperatures, cutoff, convergence threshold and final prior scale
   * must be positive, max_iterations a non-negative integer and anneal_variance a boolean; the DAF settings must also
   * pass check() (min_weight in [0, 1), final_prior_scale at least 1). Unknown keys are rejected, so that a misspelt
   * key is not silently ignored. A `"field"` key is unknown too: the field is configured by the `"field_model"` key of
   * sand::geoinfo.
   *
   * Example:
   * \code{.json}
   * "globals" : {
   *   "sand::root_tgeomanager" : { "geometry" : "..." },
   *   "sand::geoinfo" : { "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] } },
   *   "sand::particle_table" : { "extra_table" : "particle_table/light_nuclei.json" },
   *   "sand::tracker::kalman::engine" : {
   *     "calibration" : { "drift_velocity" : 0.05, "wire_velocity" : 200.0, "time_resolution" : 3.5, "t0_offset" : 0.0 },
   *     "propagator" : { "max_step" : 50.0, "max_slope" : 1000.0 },
   *     "daf" : { "temperatures" : [81, 81, 9, 4, 1, 1], "chi2_cut" : 9.0, "max_iterations" : 10,
   *               "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
   *               "initial_weights" : "equal", "final_prior_scale" : 1e4 }
   *   }
   * }
   * \endcode
   *
   * sand::particle_table is needed only by the modules that call hypothesis_from_pdg(); the extra table only for the
   * light nuclei.
   *
   * See docs/kalman_filter.md, section "3. Engine and session".
   */
  class engine : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the engine from its configuration (see the table above), with the field of sand::geoinfo.
     * @throws ufw::exception on an invalid configuration, or if sand::geoinfo has no field
     */
    explicit engine(const ufw::config&);
    ~engine();

    engine(const engine&)             = delete;
    engine& operator= (const engine&) = delete;

    /// What the reconstruction assumes about the detector response
    const reco_calibration& calibration() const { return m_calibration; }
    /// Runge-Kutta settings of the sessions
    const propagator_config& propagator_settings() const { return m_propagator; }
    /// Settings of the deterministic annealing filter of the sessions
    const daf_config& daf_settings() const { return m_daf; }

    /**
     * @brief A new session, with a probe of the field of sand::geoinfo and copies of the settings of the engine
     * (calibration, propagator and DAF).
     *
     * The session must not outlive the engine and sand::geoinfo (both global data of the job).
     */
    session make_session() const;

   private:
    const sand::magnetic_field* m_field; ///< Field of sand::geoinfo, not owned
    reco_calibration m_calibration;      ///< Reconstruction calibration
    propagator_config m_propagator;      ///< Runge-Kutta settings
    daf_config m_daf;                    ///< Settings of the deterministic annealing filter
  };

} // namespace sand::tracker::kalman

UFW_DECLARE_COMPLEX_DATA(sand::tracker::kalman::engine);
