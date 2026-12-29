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

// The methods are the functions of the library with the field, the material and the calibration of the job.
BOOST_AUTO_TEST_CASE(propagation_and_expected_tdc_of_the_job) {
  auto& context           = sand::test::tracker_context();
  auto const& k           = context.instance<tracker_kalman>();
  auto const& wire        = *context.instance<sand::geoinfo>().tracker().get_plane_by_z_order(0)->wires.front();
  auto const& calibration = context.instance<sand::tracker::tracker_calibration>().at(wire);
  sand::particle const pion{211, "pi+", 139.57039, 1., "Meson"};
  sand::tracker::state from;
  from.par         = sand::tracker::state::vector_t(wire.head.x() + 10., wire.head.y() + 3., 0.1, -0.2, 0.001, 50.);
  from.z           = wire.z() - 30.;
  auto const moved = k.propagate_to_plane(from, wire.z(), pion, 0.1);
  auto const same  = sand::tracker::kalman::propagate_to_plane(from, wire.z(), pion, 0.1, k.propagation());
  BOOST_TEST_REQUIRE(moved.has_value());
  BOOST_TEST_REQUIRE(same.has_value());
  BOOST_TEST((moved->state.par == same->state.par));
  BOOST_TEST(k.expected_tdc(moved->state, wire, -1).value
             == sand::tracker::kalman::expected_tdc(moved->state, wire, -1, calibration).value);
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
