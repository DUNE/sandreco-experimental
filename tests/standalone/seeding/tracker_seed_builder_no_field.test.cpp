#define BOOST_TEST_MODULE tracker_seed_builder_no_field
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <seeding/seed_builder.hpp>

#include <geoinfo/geoinfo.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <string>

// sand::tracker::seeding::seed_builder takes the field of sand::geoinfo from sand::tracker::tracker_kalman: with a
// sand::geoinfo that has no field, the construction fails with the error of sand::geoinfo::field(),
// whose message says how to configure it.
// sand::geoinfo is a global of the context, built once per program, so this case has its own test program.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// The job context: the globals of the seed builder, with a geoinfo without the "field_model" key.
  void context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{{"globals",
                          {{"sand::root_tgeomanager", {{"geometry", edep}}},
                           {"sand::geoinfo", ufw::json::object()},
                           {"sand::tracker::tracker_calibration", sand::test::tracker_calibration_config()},
                           {"sand::tracker::tracker_material", {{"type", "none"}}},
                           {"sand::tracker::tracker_kalman", sand::test::tracker_kalman_config()}}},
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
  std::string what;
  try {
    sand::tracker::seeding::seed_builder const b{ufw::config(sand::test::tracker_seed_builder_config())};
  } catch (const sand::geoinfo::field_not_configured& e) {
    what = e.what();
  }
  BOOST_CHECK_MESSAGE(contains(what, "sand::geoinfo: no magnetic field configured"),
                      "unexpected error: '" << what << "'");
  BOOST_CHECK_MESSAGE(contains(what, R"(Add "field_model" : {)"),
                      "the error does not say how to configure the field: " << what);
}

FIX_TEST_EXIT
