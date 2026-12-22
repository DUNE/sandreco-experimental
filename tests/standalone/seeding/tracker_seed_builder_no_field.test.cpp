#define BOOST_TEST_MODULE tracker_seed_builder_no_field
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <seeding/seed_builder.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <stdexcept>
#include <string>

// sand::tracker::seeding::seed_builder takes the field from sand::geoinfo: with a sand::geoinfo that has no field, the
// construction fails with std::invalid_argument (a configuration error) and a message that says how to configure it.
// sand::geoinfo is a global of the context, built once per program, so this case has its own test program.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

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
  std::string what;
  try {
    sand::tracker::seeding::seed_builder const b{ufw::config(sand::test::tracker_seed_builder_config())};
  } catch (const std::invalid_argument& e) {
    what = e.what();
  }
  BOOST_CHECK_MESSAGE(contains(what, "sand::tracker::seeding::seed_builder: sand::geoinfo has no magnetic field"),
                      "unexpected error: '" << what << "'");
  BOOST_CHECK_MESSAGE(contains(what, R"(Configure the "field_model" key of sand::geoinfo)"),
                      "the error does not say how to configure the field: " << what);
}

FIX_TEST_EXIT
