#define BOOST_TEST_MODULE kalman_engine_no_field
#include <boost/test/included/unit_test.hpp>

#include <kalman_engine/engine.hpp>
#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <string>

// sand::tracker::kalman::engine takes the field from sand::geoinfo: with a sand::geoinfo that has no field, the
// construction fails with the error of sand::geoinfo::field(), whose message says how to configure it. sand::geoinfo is
// a global of the context, built once per program, so this case has its own test program.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using sand::tracker::kalman::engine;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// The job context: geometry and a geoinfo without the "field_model" key, as globals.
  void context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals", {{"sand::root_tgeomanager", {{"geometry", edep}}}, {"sand::geoinfo", ufw::json::object()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }
} // namespace

BOOST_AUTO_TEST_CASE(geoinfo_without_field) {
  context();
  ufw::config const cfg = ufw::json::parse(R"({
    "calibration" : { "drift_velocity" : 0.04, "wire_velocity" : 180.0, "time_resolution" : 2.5, "t0_offset" : 12.0 },
    "propagator" : { "max_step" : 20.0, "max_slope" : 50.0 },
    "daf" : { "temperatures" : [81, 81, 9, 4, 1, 1], "chi2_cut" : 9.0, "max_iterations" : 10,
              "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
              "initial_weights" : "equal", "final_prior_scale" : 1e4 },
    "material_model" : { "type" : "none" }
  })");
  std::string what;
  try {
    engine const kf(cfg);
  } catch (const sand::geoinfo::field_not_configured& e) {
    what = e.what();
  }
  BOOST_CHECK_MESSAGE(contains(what, "sand::geoinfo: no magnetic field configured"),
                      "unexpected error: '" << what << "'");
  BOOST_CHECK_MESSAGE(contains(what, R"(Add "field_model" : {)"),
                      "the error does not say how to configure the field: " << what);
}

FIX_TEST_EXIT
