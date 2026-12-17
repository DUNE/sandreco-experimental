#define BOOST_TEST_MODULE geoinfo_field
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <exception>
#include <random>
#include <string>

// What concerns sand::geoinfo: its "field_model" key, the error without it, the rejection of its former name "field",
// and field_at against a probe. The field types
// alone are tested in tests/standalone/magnetic_field/magnetic_field.test.cpp.
//
// Geometry of the sandreco data in the image (the same file as the framework tests): sand::geoinfo inspects the
// loaded geometry when it is built.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using sand::dir_3d;
using sand::geoinfo;
using sand::pos_3d;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  // Centre of volSAND in the global frame [mm]
  double constexpr cy = -2384.73, cz = 23910.;

  /// The job context, with the geometry as a global: one root_tgeomanager for the whole test program.
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{{"globals", {{"sand::root_tgeomanager", {{"geometry", edep}}}}}, {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  /// geoinfo with the given value of the "field_model" key, null included.
  geoinfo make_geoinfo(const ufw::json& field) {
    context();
    ufw::json cfg      = ufw::json::object();
    cfg["field_model"] = field;
    return geoinfo(ufw::config(cfg));
  }

  /// geoinfo without a "field_model" key.
  geoinfo make_geoinfo_without_field() {
    context();
    return geoinfo(ufw::config(ufw::json::object()));
  }

  /// Configuration of a uniform field [T].
  ufw::json uniform_config(const ufw::json& value) { return {{"type", "uniform"}, {"value", value}}; }

  /// geoinfo with a uniform field of 0.6 T along x, built once and shared by the probe test case.
  const geoinfo& uniform_geoinfo() {
    static geoinfo const g = make_geoinfo(uniform_config(ufw::json::array({0.6, 0., 0.})));
    return g;
  }

  /// Expected form of the "field_model" configuration, as given by the error messages
  char const* const expected_form = R"({ "type" : "uniform", "value" : [Bx, By, Bz] } (T))";

  bool contains(const std::string& s, const char* what) { return s.find(what) != std::string::npos; }

  void check_field(const dir_3d& b, double bx, double by, double bz) {
    BOOST_CHECK_CLOSE_FRACTION(b.X() + 10., bx + 10., 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(b.Y() + 10., by + 10., 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(b.Z() + 10., bz + 10., 1e-12);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(configuration)

// The "field_model" key reaches the field of geoinfo: the same value everywhere, in SAND, outside it and outside the world,
// from field_at and a probe.
BOOST_AUTO_TEST_CASE(uniform) {
  auto const g = make_geoinfo(uniform_config(ufw::json::array({0.1, -0.2, 0.3})));
  BOOST_REQUIRE(g.has_field());
  auto const* u = dynamic_cast<const sand::uniform_field*>(&g.field());
  BOOST_REQUIRE(u);
  check_field(u->value(), 0.1, -0.2, 0.3);
  BOOST_CHECK_EQUAL(g.field().description(), "uniform field (0.1, -0.2, 0.3) T");
  auto probe = g.make_field_probe();
  for (auto const& p : {pos_3d(0., cy, cz), pos_3d(0., cy, cz + 2100.), pos_3d(0., cy, cz + 3000.),
                        pos_3d(0., cy, cz + 6000.), pos_3d(0., 0., 1e9), pos_3d(-1e9, 1e9, -1e9)}) {
    check_field(g.field_at(p), 0.1, -0.2, 0.3);
    check_field(probe.field_at(p), 0.1, -0.2, 0.3);
  }
}

// Without a "field_model" key: no field, a clear error from field, field_at and make_field_probe, nothing else changes.
BOOST_AUTO_TEST_CASE(missing_key) {
  auto const g = make_geoinfo_without_field();
  BOOST_CHECK(!g.has_field());
  BOOST_CHECK_THROW(g.field(), geoinfo::field_not_configured);
  BOOST_CHECK_THROW(g.field_at(pos_3d(0., cy, cz)), geoinfo::field_not_configured);
  BOOST_CHECK_THROW(g.make_field_probe(), geoinfo::field_not_configured);
  try {
    g.field_at(pos_3d(0., cy, cz));
  } catch (const std::exception& e) {
    BOOST_CHECK(contains(e.what(), "no magnetic field configured"));
    BOOST_CHECK(contains(e.what(), "\"field_model\""));
    BOOST_CHECK(contains(e.what(), R"("field_model" : { "type" : "uniform", "value" : [Bx, By, Bz] } (T))"));
  }
  // other geoinfo services still work
  BOOST_CHECK_NO_THROW(g.tracker());
}

// An invalid "field_model" stops the construction of geoinfo, with the message of sand::magnetic_field::create() (the
// invalid configurations themselves are tested in the magnetic_field test).
BOOST_AUTO_TEST_CASE(invalid) {
  std::string message;
  try {
    make_geoinfo(ufw::json::array({0.6, 0., 0.}));
  } catch (const std::exception& e) {
    message = e.what();
  }
  BOOST_TEST_INFO(message);
  BOOST_REQUIRE(!message.empty()); // it threw
  BOOST_CHECK(contains(message, "must be an object"));
  BOOST_CHECK(contains(message, expected_form));
}

// The former name of "field_model", "field", is an unknown key: it stops the construction of geoinfo, also with a
// valid value and next to a valid "field_model", and the message names the new key. It is neither an alias nor ignored.
BOOST_AUTO_TEST_CASE(old_field_key_rejected) {
  auto const valid = uniform_config(ufw::json::array({0.6, 0., 0.}));
  for (auto const& cfg : {ufw::json{{"field", valid}}, ufw::json{{"field", valid}, {"field_model", valid}}}) {
    context();
    std::string message;
    try {
      geoinfo const g{ufw::config(cfg)};
    } catch (const std::exception& e) {
      message = e.what();
    }
    BOOST_TEST_INFO(cfg.dump());
    BOOST_REQUIRE(!message.empty()); // it threw
    BOOST_TEST_INFO(message);
    BOOST_CHECK(contains(message, "unknown key 'field'"));
    BOOST_CHECK(contains(message, "'field_model'"));
    BOOST_CHECK(contains(message, R"("field_model" : { "type" : "uniform", "value" : [Bx, By, Bz] } (T))"));
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(probe)

// A probe and field_at agree on random points in and around SAND, visited in random order and along lines.
BOOST_AUTO_TEST_CASE(same_as_field_at) {
  auto const& g = uniform_geoinfo();
  auto probe    = g.make_field_probe();
  std::mt19937_64 rng(12345);
  std::uniform_real_distribution<double> u(-4000., 4000.);
  int different = 0;
  for (int i = 0; i < 10000; ++i) {
    pos_3d const p(u(rng), cy + u(rng), cz + u(rng));
    different += g.field_at(p) != probe.field_at(p);
  }
  for (int line = 0; line < 20; ++line) {
    double const x = -1500. + 150. * line, y = cy - 1500. + 150. * line, tx = 0.3 - 0.03 * line, ty = -0.2;
    for (double z = cz - 4000.; z < cz + 4000.; z += 10.) {
      pos_3d const p(x + tx * (z - cz), y + ty * (z - cz), z);
      different += g.field_at(p) != probe.field_at(p);
    }
  }
  BOOST_CHECK_EQUAL(different, 0);
  check_field(probe.field_at(pos_3d(0., cy, cz)), 0.6, 0., 0.);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
