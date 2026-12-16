#pragma once

// common/version.h must precede the ufw headers
#include <common/version.h>

#include <reference_config.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <string>

/**
 * @file tracker_test_context.hpp
 * @brief A ufw context for the standalone tests of the tracker chain: the geometry of the sandreco test data, a
 *        sand::geoinfo with the drift configuration and the field of the framework tests (0.6 T along x), and the
 *        global sand::tracker::seeding::seed_builder with the values of its reference configuration. One context per
 *        test program, made at the first call: a global has one configuration per program.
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
            {"sand::tracker::seeding::seed_builder", reference_values("seed_builder")}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

} // namespace sand::test
