#define BOOST_TEST_MODULE magnetic_field
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <ufw/config.hpp>

#include <exception>
#include <string>
#include <utility>

// The field types alone, without the geometry: the field is built with sand::magnetic_field::create() or as a
// sand::uniform_field. What concerns sand::geoinfo is in tests/standalone/geoinfo/geoinfo_field.test.cpp.

using sand::dir_3d;
using sand::field_probe;
using sand::magnetic_field;
using sand::pos_3d;
using sand::uniform_field;

namespace {
  // Centre of volSAND in the global frame [mm], as in the geoinfo test: only a point, no geometry is loaded
  double constexpr cy = -2384.73, cz = 23910.;

  /// Configuration of a uniform field [T].
  ufw::json uniform_config(const ufw::json& value) { return {{"type", "uniform"}, {"value", value}}; }

  /// A uniform field of 0.6 T along x, built once and shared by the probe test cases.
  const magnetic_field& uniform_06() {
    static auto const f = magnetic_field::create(uniform_config(ufw::json::array({0.6, 0., 0.})));
    return *f;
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

// A uniform field: the same value everywhere, in SAND, outside it and outside the world, from at() and a probe.
BOOST_AUTO_TEST_CASE(uniform) {
  auto const f = magnetic_field::create(uniform_config(ufw::json::array({0.1, -0.2, 0.3})));
  BOOST_REQUIRE(f);
  auto const* u = dynamic_cast<const uniform_field*>(f.get());
  BOOST_REQUIRE(u);
  check_field(u->value(), 0.1, -0.2, 0.3);
  BOOST_CHECK_EQUAL(f->description(), "uniform field (0.1, -0.2, 0.3) T");
  field_probe probe(*f);
  for (auto const& p : {pos_3d(0., cy, cz), pos_3d(0., cy, cz + 2100.), pos_3d(0., cy, cz + 3000.),
                        pos_3d(0., cy, cz + 6000.), pos_3d(0., 0., 1e9), pos_3d(-1e9, 1e9, -1e9)}) {
    check_field(f->at(p), 0.1, -0.2, 0.3);
    check_field(probe.field_at(p), 0.1, -0.2, 0.3);
  }
  auto const zero = magnetic_field::create(uniform_config(ufw::json::array({0, 0, 0}))); // integers are numbers too
  check_field(zero->at(pos_3d(0., cy, cz)), 0., 0., 0.);
}

// Invalid configurations are errors whose message gives the expected form, the offending value (the whole
// "field_model" unless offending is given) and what is wrong (what, if given). The checks are done in order: form,
// type, keys of the type, values, so that the message names the actual error.
BOOST_AUTO_TEST_CASE(invalid) {
  auto const bad = [](const char* text, const char* what = nullptr, const char* offending = nullptr) {
    BOOST_TEST_CONTEXT(text) {
      auto const field = ufw::json::parse(text);
      std::string message;
      try {
        magnetic_field::create(field);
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
  bad(R"({ "type" : 1, "value" : [0.6, 0, 0] })", "'field_model.type' must be a string", "1");
  bad(R"({ "type" : ["uniform"], "value" : [0.6, 0, 0] })", "'field_model.type' must be a string", R"(["uniform"])");
  bad(R"({ "type" : "map", "value" : [0.6, 0, 0] })", R"(unknown 'field_model.type' "map"; accepted types: "uniform")");
  bad(R"({ "type" : "Uniform", "value" : [0.6, 0, 0] })", R"(unknown 'field_model.type' "Uniform")");
  // keys of "uniform"
  bad(R"({ "type" : "uniform" })", "missing key 'value'");
  bad(R"({ "type" : "uniform", "value" : [0.6, 0, 0], "unit" : "T" })", "unknown key 'unit'");
  bad(R"({ "type" : "uniform", "value" : "not checked before the keys", "unit" : "T" })", "unknown key 'unit'");
  bad(R"({ "type" : "uniform", "Value" : [0.6, 0, 0] })", "unknown key 'Value'");
  // value
  bad(R"({ "type" : "uniform", "value" : [0.6, 0] })", "'field_model.value' must be an array", "[0.6, 0]");
  bad(R"({ "type" : "uniform", "value" : [0.6, 0, 0, 0] })", "'field_model.value' must be an array", "[0.6, 0, 0, 0]");
  bad(R"({ "type" : "uniform", "value" : [] })", "'field_model.value' must be an array", "[]");
  bad(R"({ "type" : "uniform", "value" : [0.6, "0", 0] })", "'field_model.value' must be an array", R"([0.6, "0", 0])");
  bad(R"({ "type" : "uniform", "value" : [0.6, null, 0] })", "'field_model.value' must be an array", "[0.6, null, 0]");
  bad(R"({ "type" : "uniform", "value" : 0.6 })", "'field_model.value' must be an array", "0.6");
  bad(R"({ "type" : "uniform", "value" : { "x" : 0.6 } })", "'field_model.value' must be an array", R"({ "x" : 0.6 })");
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(probe)

// Probes are independent of each other, movable and usable after a move; an unbound probe throws.
BOOST_AUTO_TEST_CASE(move_and_unbound) {
  auto const& f = uniform_06();
  field_probe unbound;
  BOOST_CHECK(!unbound);
  BOOST_CHECK_THROW(unbound.field_at(pos_3d(0., cy, cz)), std::exception);

  field_probe a(f);
  field_probe b(f);
  BOOST_CHECK(a);
  BOOST_CHECK(b);
  check_field(a.field_at(pos_3d(0., cy, cz)), 0.6, 0., 0.);
  check_field(b.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);

  field_probe kept;
  kept = std::move(a);
  BOOST_CHECK(kept);
  check_field(kept.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);
  field_probe moved(std::move(kept));
  BOOST_CHECK(moved);
  check_field(moved.field_at(pos_3d(0., cy, cz)), 0.6, 0., 0.);

  // moved-from probes are unbound and throw
  BOOST_CHECK(!a);
  BOOST_CHECK(!kept);
  BOOST_CHECK_THROW(a.field_at(pos_3d(0., cy, cz)), std::exception);
  BOOST_CHECK_THROW(kept.field_at(pos_3d(0., cy, cz)), std::exception);
  // a moved-from probe can be bound again
  a = field_probe(f);
  BOOST_CHECK(a);
  check_field(a.field_at(pos_3d(0., cy, cz + 3000.)), 0.6, 0., 0.);
  // a probe bound to a field built directly, without create()
  uniform_field const direct_field(dir_3d(0., 0., -1.));
  field_probe direct(direct_field);
  check_field(direct.field_at(pos_3d(1., 2., 3.)), 0., 0., -1.);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
