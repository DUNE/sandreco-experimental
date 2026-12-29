#define BOOST_TEST_MODULE tracker_kalman
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <geoinfo/geoinfo.hpp>
#include <tracker_kalman/tracker_kalman.hpp>
#include <tracker_material/tracker_material.hpp>

#include <ufw/config.hpp>

#include <stdexcept>
#include <string>

// The global sand::tracker::tracker_kalman: its configuration, and what it gives to the propagations.

using sand::tracker::tracker_kalman;

namespace {

  /// The message of the configuration error of a job, empty if there is none
  std::string error_of(const ufw::json& cfg) {
    sand::test::tracker_context();
    try {
      tracker_kalman const k{ufw::config(cfg)};
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

} // namespace

// The same field and material objects as the globals of the job, and the step of the configuration.
BOOST_AUTO_TEST_CASE(propagation_of_the_job) {
  auto& context = sand::test::tracker_context();
  tracker_kalman const k{ufw::config(ufw::json{{"max_step", 20.}})};
  BOOST_TEST(&k.propagation().field == &context.instance<sand::geoinfo>().field());
  BOOST_TEST(&k.propagation().material == &context.instance<sand::tracker::tracker_material>().model());
  BOOST_TEST(k.propagation().max_step == 20.);
}

BOOST_AUTO_TEST_CASE(wrong_configurations) {
  for (auto const& value : {ufw::json("50"), ufw::json(true), ufw::json(nullptr), ufw::json(0.), ufw::json(-1.)}) {
    auto const what = error_of({{"max_step", value}});
    BOOST_CHECK_MESSAGE(contains(what, "sand::tracker::tracker_kalman: 'max_step'"), value.dump() << ": " << what);
  }
  auto const missing = error_of(ufw::json::object());
  BOOST_CHECK_MESSAGE(contains(missing, "sand::tracker::tracker_kalman: missing required key 'max_step'"), missing);
  auto const unknown = error_of({{"max_step", 50.}, {"field", 1}});
  BOOST_CHECK_MESSAGE(contains(unknown, "sand::tracker::tracker_kalman: unknown key 'field'"), unknown);
}

FIX_TEST_EXIT
