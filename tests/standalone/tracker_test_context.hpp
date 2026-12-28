#pragma once

// common/version.h must precede the ufw headers
#include <common/version.h>

#include <common/timerange.h>
#include <tracker_calibration/wire_calibration.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <string>

/**
 * @file tracker_test_context.hpp
 * @brief A ufw context for the standalone tests of the tracker chain: the geometry of the sandreco test data, a
 *        sand::geoinfo with the drift configuration and the field of the framework tests (0.6 T along x), and the
 *        global sand::tracker::seeding::seed_builder with the configuration of tracker_seed_builder_config() and the
 *        globals that it uses. One context per test program, made at the first call: a global has one configuration per
 *        program.
 *
 * SAND_IMAGE_DATA_DIR is the data directory of the image, defined by add_test_with_libs().
 */

namespace sand::test {

  /// The configuration of sand::geoinfo of the context
  inline ufw::json tracker_geoinfo_config() {
    return ufw::json::parse(R"({
      "drift" : { "view_angle" : [0.0, -0.087266463, 0.087266463], "view_offset" : [10.0, 10.0, 10.0],
                  "view_spacing" : [10.0, 10.0, 10.0] },
      "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
    })");
  }

  /// The configuration of sand::tracker::tracker_calibration of the tests, with a t0 that is not zero
  inline ufw::json tracker_calibration_config(double t0 = 12.) {
    return {{"drift_velocity", 0.05}, {"wire_velocity", 200.}, {"time_resolution", 3.5}, {"t0", t0}};
  }

  /// The configuration of sand::tracker::kalman::engine of the tests: that of the framework tests
  inline ufw::json tracker_engine_config() {
    return ufw::json::parse(R"({
      "max_step" : 50.0,
      "daf" : { "temperatures" : [81.0, 81.0, 9.0, 4.0, 1.0, 1.0], "chi2_cut" : 9.0, "max_iterations" : 10,
                "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
                "initial_weights" : "equal", "final_prior_scale" : 10000.0 }
    })");
  }

  /// The crossing interval of a hit, as sand::tracker::hit_builder makes it
  inline sand::reco::timerange crossing_interval(double tdc, double max_radius, double wire_length,
                                                 const sand::tracker::wire_calibration& calibration) {
    double const latest = tdc - calibration.t0;
    double const earliest =
        tdc - (max_radius / calibration.drift_velocity + wire_length / calibration.wire_velocity + calibration.t0);
    return sand::reco::timerange(0.5 * (earliest + latest), earliest, latest);
  }

  /// The configuration of sand::tracker::seeding::seed_builder of the context: the values of the framework tests
  inline ufw::json tracker_seed_builder_config() {
    return ufw::json::parse(R"({
      "points" : { "max_chi2" : 9.0, "min_crossing" : 0.05 },
      "triplets" : { "max_gap" : 1, "max_slope" : 2.0, "max_line_chi2" : 9.0 },
      "bending_frame" : { "min_sin" : 0.1 },
      "fit" : { "max_iterations" : 10, "convergence" : 0.01, "prior_position" : 20.0, "prior_slope" : 0.5,
                "prior_qop" : 0.01, "start_offsets" : [0.0, -4.0, 4.0], "ambiguity_chi2" : 4.0 },
      "min_wires" : 7,
      "max_chi2_ndf" : 5.0,
      "min_momentum" : 20.0,
      "window_tolerance" : 10.0,
      "unique_points" : true,
      "covariance" : { "sigma_x" : 2.0, "sigma_y" : 0.2, "sigma_tx" : 0.03, "sigma_ty" : 0.01,
                       "sigma_qop_relative" : 0.5, "sigma_qop_min" : 0.0001 }
    })");
  }

  /// Make the context once and return it; ufw::context::current() is then this context
  inline ufw::context& tracker_context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", tracker_geoinfo_config()},
            {"sand::tracker::tracker_calibration", tracker_calibration_config()},
            {"sand::tracker::kalman::engine", tracker_engine_config()},
            {"sand::tracker::seeding::seed_builder", tracker_seed_builder_config()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

} // namespace sand::test
