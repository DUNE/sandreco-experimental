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
 *        globals of the calibration, the material and the propagation. One context per test program, made at the first
 *        call: a global has one configuration per program.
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

  /// The configuration of sand::tracker::tracker_kalman of the tests: that of the framework tests
  inline ufw::json tracker_kalman_config() { return {{"max_step", 50.}}; }

  /// The crossing interval of a hit, as sand::tracker::hit_builder makes it
  inline sand::reco::timerange crossing_interval(double tdc, double max_radius, double wire_length,
                                                 const sand::tracker::wire_calibration& calibration) {
    double const latest = tdc - calibration.t0;
    double const earliest =
        tdc - (max_radius / calibration.drift_velocity + wire_length / calibration.wire_velocity + calibration.t0);
    return sand::reco::timerange(0.5 * (earliest + latest), earliest, latest);
  }

  /// Make the context once and return it; ufw::context::current() is then this context. The first call chooses the
  /// material of the program: "none", or "map" for that of the geometry
  inline ufw::context& tracker_context(const std::string& material = "none") {
    static ufw::context ctx;
    static bool const initialized = [&material] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", tracker_geoinfo_config()},
            {"sand::tracker::tracker_calibration", tracker_calibration_config()},
            {"sand::material_table", ufw::json::object()},
            {"sand::tracker::tracker_material", {{"type", material}}},
            {"sand::tracker::tracker_kalman", tracker_kalman_config()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

} // namespace sand::test
