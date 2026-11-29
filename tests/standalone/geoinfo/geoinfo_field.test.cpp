#define BOOST_TEST_MODULE geoinfo_field
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/field_info.hpp>
#include <geoinfo/geoinfo.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <exception>
#include <random>
#include <string>
#include <utility>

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

  /// geoinfo with the given value of the "field" key, null included.
  geoinfo make_geoinfo(const ufw::json& field) {
    context();
    ufw::json cfg = ufw::json::object();
    cfg["field"]  = field;
    return geoinfo(ufw::config(cfg));
  }

  /// geoinfo without a "field" key.
  geoinfo make_geoinfo_without_field() {
    context();
    return geoinfo(ufw::config(ufw::json::object()));
  }

  /// Configuration of a uniform field [T].
  ufw::json uniform_config(const ufw::json& value) { return {{"type", "uniform"}, {"value", value}}; }

  /// geoinfo with a uniform field of 0.6 T along x, built once and shared by the probe test cases.
  const geoinfo& uniform_geoinfo() {
    static geoinfo const g = make_geoinfo(uniform_config(ufw::json::array({0.6, 0., 0.})));
    return g;
  }

  /// Expected form of the "field" configuration, as given by the error messages
  char const* const expected_form = R"({ "type" : "uniform", "value" : [Bx, By, Bz] } (T))";

  bool contains(const std::string& s, const char* what) { return s.find(what) != std::string::npos; }

  void check_field(const dir_3d& b, double bx, double by, double bz) {
    BOOST_CHECK_CLOSE_FRACTION(b.X() + 10., bx + 10., 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(b.Y() + 10., by + 10., 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(b.Z() + 10., bz + 10., 1e-12);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(configuration)

// A uniform field: the same value everywhere, in SAND, outside it and outside the world, from field_at and a probe.
BOOST_AUTO_TEST_CASE(uniform) {
  auto const g = make_geoinfo(uniform_config(ufw::json::array({0.1, -0.2, 0.3})));
  BOOST_REQUIRE(g.has_field());
  auto const* u = dynamic_cast<const geoinfo::uniform_field*>(&g.field());
  BOOST_REQUIRE(u);
  check_field(u->value(), 0.1, -0.2, 0.3);
  BOOST_CHECK_EQUAL(g.field().description(), "uniform field (0.1, -0.2, 0.3) T");
  auto probe = g.make_field_probe();
  for (auto const& p : {pos_3d(0., cy, cz), pos_3d(0., cy, cz + 2100.), pos_3d(0., cy, cz + 3000.),
                        pos_3d(0., cy, cz + 6000.), pos_3d(0., 0., 1e9), pos_3d(-1e9, 1e9, -1e9)}) {
    check_field(g.field_at(p), 0.1, -0.2, 0.3);
    check_field(probe.field_at(p), 0.1, -0.2, 0.3);
  }
  auto const zero = make_geoinfo(uniform_config(ufw::json::array({0, 0, 0}))); // integers are numbers too
  check_field(zero.field_at(pos_3d(0., cy, cz)), 0., 0., 0.);
}

// Without a "field" key: no field, a clear error from field, field_at and make_field_probe, nothing else changes.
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
    BOOST_CHECK(contains(e.what(), "\"field\""));
    BOOST_CHECK(contains(e.what(), R"("field" : { "type" : "uniform", "value" : [Bx, By, Bz] } (T))"));
  }
  // other geoinfo services still work
  BOOST_CHECK_NO_THROW(g.tracker());
}

// Invalid configurations are errors whose message gives the expected form, the offending value (the whole "field"
// unless offending is given) and what is wrong (what, if given). The checks are done in order: form, type, keys of
// the type, values, so that the message names the actual error.
BOOST_AUTO_TEST_CASE(invalid) {
  auto const bad = [](const char* text, const char* what = nullptr, const char* offending = nullptr) {
    BOOST_TEST_CONTEXT(text) {
      auto const field = ufw::json::parse(text);
      std::string message;
      try {
        make_geoinfo(field);
      } catch (const std::exception& e) {
        message = e.what();
      }
      BOOST_TEST_INFO(message);
      BOOST_REQUIRE(!message.empty()); // it threw
      BOOST_CHECK(contains(message, expected_form));
      auto const value = offending ? ufw::json::parse(offending).dump() : field.dump();
      BOOST_CHECK(contains(message, ("got " + value).c_str()));
      if (what) {
        BOOST_CHECK(contains(message, what));
      }
    }
  };
  // not an object
  bad(R"([0.6, 0, 0])", "must be an object");
  bad(R"(0.6)", "must be an object");
  bad(R"("uniform")", "must be an object");
  bad(R"(null)", "must be an object");
  bad(R"(true)", "must be an object");
  // type
  bad(R"({})", "missing key 'type'");
  bad(R"({ "value" : [0.6, 0, 0] })", "missing key 'type'");
  bad(R"({ "value" : "not checked before the type" })", "missing key 'type'");
  bad(R"({ "source" : "gdml", "file" : "geometries/sand/SAND_opt3_DRIFT1.gdml" })", "missing key 'type'");
  bad(R"({ "type" : 1, "value" : [0.6, 0, 0] })", "'field.type' must be a string", "1");
  bad(R"({ "type" : ["uniform"], "value" : [0.6, 0, 0] })", "'field.type' must be a string", R"(["uniform"])");
  bad(R"({ "type" : "map", "value" : [0.6, 0, 0] })", R"(unknown 'field.type' "map"; accepted types: "uniform")");
  bad(R"({ "type" : "Uniform", "value" : [0.6, 0, 0] })", R"(unknown 'field.type' "Uniform")");
  // keys of "uniform"
  bad(R"({ "type" : "uniform" })", "missing key 'value'");
  bad(R"({ "type" : "uniform", "value" : [0.6, 0, 0], "unit" : "T" })", "unknown key 'unit'");
  bad(R"({ "type" : "uniform", "value" : "not checked before the keys", "unit" : "T" })", "unknown key 'unit'");
  bad(R"({ "type" : "uniform", "Value" : [0.6, 0, 0] })", "unknown key 'Value'");
  // value
  bad(R"({ "type" : "uniform", "value" : [0.6, 0] })", "'field.value' must be an array", "[0.6, 0]");
  bad(R"({ "type" : "uniform", "value" : [0.6, 0, 0, 0] })", "'field.value' must be an array", "[0.6, 0, 0, 0]");
  bad(R"({ "type" : "uniform", "value" : [] })", "'field.value' must be an array", "[]");
  bad(R"({ "type" : "uniform", "value" : [0.6, "0", 0] })", "'field.value' must be an array", R"([0.6, "0", 0])");
  bad(R"({ "type" : "uniform", "value" : [0.6, null, 0] })", "'field.value' must be an array", "[0.6, null, 0]");
  bad(R"({ "type" : "uniform", "value" : 0.6 })", "'field.value' must be an array", "0.6");
  bad(R"({ "type" : "uniform", "value" : { "x" : 0.6 } })", "'field.value' must be an array", R"({ "x" : 0.6 })");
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

// Probes are independent of each other, movable and usable after a move; an unbound probe throws.
BOOST_AUTO_TEST_CASE(move_and_unbound) {
  auto const& g = uniform_geoinfo();
  geoinfo::field_probe unbound;
  BOOST_CHECK(!unbound);
  BOOST_CHECK_THROW(unbound.field_at(pos_3d(0., cy, cz)), std::exception);

  auto a = g.make_field_probe();
  auto b = g.make_field_probe();
  BOOST_CHECK(a);
  BOOST_CHECK(b);
  check_field(a.field_at(pos_3d(0., cy, cz)), 0.6, 0., 0.);
  check_field(b.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);

  geoinfo::field_probe kept;
  kept = std::move(a);
  BOOST_CHECK(kept);
  check_field(kept.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);
  geoinfo::field_probe moved(std::move(kept));
  BOOST_CHECK(moved);
  check_field(moved.field_at(pos_3d(0., cy, cz)), 0.6, 0., 0.);

  // moved-from probes are unbound and throw
  BOOST_CHECK(!a);
  BOOST_CHECK(!kept);
  BOOST_CHECK_THROW(a.field_at(pos_3d(0., cy, cz)), std::exception);
  BOOST_CHECK_THROW(kept.field_at(pos_3d(0., cy, cz)), std::exception);
  // a moved-from probe can be bound again
  a = g.make_field_probe();
  BOOST_CHECK(a);
  check_field(a.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);
  // a probe bound directly to a field, without geoinfo
  geoinfo::uniform_field const f(dir_3d(0., 0., -1.));
  geoinfo::field_probe direct(f);
  check_field(direct.field_at(pos_3d(1., 2., 3.)), 0., 0., -1.);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
