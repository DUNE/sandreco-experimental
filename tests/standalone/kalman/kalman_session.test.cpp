#define BOOST_TEST_MODULE kalman_session
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <kalman_engine/kalman/measurement.hpp>
#include <kalman_engine/kalman/propagator.hpp>
#include <kalman_engine/kalman/session.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <optional>
#include <stdexcept>
#include <cmath>
#include <type_traits>
#include <utility>
#include <vector>

using namespace sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
using sand::tracker::kalman::test::electron;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::segment_radiation_lengths;
using sand::tracker::kalman::test::standard_daf;

// A session is moved and not copied.
static_assert(!std::is_copy_constructible_v<session>, "a session must not be copyable");
static_assert(!std::is_copy_assignable_v<session>, "a session must not be copy-assignable");
static_assert(std::is_nothrow_move_constructible_v<session>, "a session must be movable");
static_assert(std::is_nothrow_move_assignable_v<session>, "a session must be move-assignable");

namespace {
  /// Calibration and Runge-Kutta settings of the tests: the library has no defaults, the tests set them.
  sand::tracker::wire_calibration const cal{0.04, 180., 2.5, 12.};
  propagator_config const prop{20., 50.};

  /// A general field (three components) [T]
  sand::uniform_field const field(sand::dir_3d(0.6, 0.05, -0.02));

  state make_state() {
    state s;
    s.z        = 0.;
    s.par[state::X]   = 10.;
    s.par[state::Y]   = -20.;
    s.par[state::TX]  = 0.3;
    s.par[state::TY]  = -0.2;
    s.par[state::QOP] = -1. / 700.;
    s.par[state::T]   = 5.;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      s.cov(i, i) = 1e-2 * (i + 1);
    }
    s.cov(state::X, state::TX) = 1e-4;
    return s;
  }

  /// Ten 4 mm graphite layers every 100 mm, from z = 50 mm to z = 950 mm
  std::vector<sand::material_layer> ten_layers() {
    std::vector<sand::material_layer> v;
    for (int i = 1; i <= 10; ++i) {
      v.push_back({100. * i - 50.,
                   4.,
                   {"Graphite", 2.21, 193.2, 0.49955, 78e-6, {0.2076, 2.9532, -0.0090, 2.4817, 2.8926, 0.14}}});
    }
    return v;
  }

  /// The two propagations are identical, bit for bit
  void check_identical(const std::optional<propagation_result>& a, const std::optional<propagation_result>& b) {
    BOOST_REQUIRE(a && b);
    BOOST_CHECK_EQUAL(a->out.z, b->out.z);
    BOOST_CHECK(a->out.motion == b->out.motion);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(a->out.par[i], b->out.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(a->F(i, j), b->F(i, j));
        BOOST_CHECK_EQUAL(a->out.cov(i, j), b->out.cov(i, j));
      }
    }
  }
} // namespace

BOOST_AUTO_TEST_SUITE(session_tests)

// A default-constructed session is unbound: operator bool is false and the operations throw.
BOOST_AUTO_TEST_CASE(unbound) {
  session s;
  BOOST_CHECK(!s);
  BOOST_CHECK_THROW(s.propagate(make_state(), 100., mu), std::logic_error);
  BOOST_CHECK_THROW(s.calibration(), std::logic_error);
  BOOST_CHECK_THROW(s.propagator_settings(), std::logic_error);
  BOOST_CHECK_THROW(s.daf_settings(), std::logic_error);
}

// A bound session keeps copies of the settings it was given.
BOOST_AUTO_TEST_CASE(bound) {
  sand::tracker::wire_calibration c = cal;
  propagator_config p = prop;
  daf_config d        = standard_daf();
  session const s(field, test::no_material, p, c, d);
  BOOST_CHECK(static_cast<bool>(s));
  c.t0        = 0.; // the session holds a copy
  p.max_step  = 1.;
  d.chi2_cut  = 1.;
  d.temperatures.clear();
  BOOST_CHECK_EQUAL(s.calibration().drift_velocity, 0.04);
  BOOST_CHECK_EQUAL(s.calibration().wire_velocity, 180.);
  BOOST_CHECK_EQUAL(s.calibration().time_resolution, 2.5);
  BOOST_CHECK_EQUAL(s.calibration().t0, 12.);
  BOOST_CHECK_EQUAL(s.propagator_settings().max_step, 20.);
  BOOST_CHECK_EQUAL(s.propagator_settings().max_slope, 50.);
  BOOST_CHECK_EQUAL(s.daf_settings().chi2_cut, 9.);
  BOOST_CHECK(s.daf_settings().temperatures == standard_daf().temperatures);
}

// session.propagate must be the free propagate with the same field and the same settings: same code, so
// identical results, in both directions.
BOOST_AUTO_TEST_CASE(propagate_matches_free_function) {
  session s(field, test::no_material, prop, cal, standard_daf());
  auto const in = make_state();
  for (double z : {1500., -800.}) {
    check_identical(s.propagate(in, z, mu), propagate(in, z, mu, field, prop));
  }
  // The field of the session is used: in another field the result differs
  sand::uniform_field const other(sand::dir_3d(0.6, 0., 0.));
  auto const a = s.propagate(in, 1500., mu);
  auto const b = propagate(in, 1500., mu, other, prop);
  BOOST_REQUIRE(a && b);
  BOOST_CHECK_NE(a->out.par[state::X], b->out.par[state::X]);
}

// With a material of its own, session.propagate(in, z, particle) is the free propagate with the same material and
// the radiation lengths of that propagation (segment_radiation_lengths()), in both directions; without layers,
// the field-only propagate (propagate_matches_free_function). The overload with a material uses it and ignores that of
// the session.
BOOST_AUTO_TEST_CASE(propagate_with_own_material) {
  sand::material_map const mb(ten_layers());
  session s(field, mb, prop, cal, standard_daf());
  auto in = make_state();
  for (double z : {1100., -300.}) {
    check_identical(s.propagate(in, z, mu),
                    propagate(in, z, mu, field, mb, segment_radiation_lengths(mb, in, z), prop));
  }
  // Backwards through the layers too
  in.z         = 1100.;
  in.motion    = z_direction::upstream;
  check_identical(s.propagate(in, 0., mu),
                  propagate(in, 0., mu, field, mb, segment_radiation_lengths(mb, in, 0.), prop));
  in = make_state();
  // The material is used: the result differs from the field-only propagation
  auto const with    = s.propagate(in, 1100., mu);
  auto const without = propagate(in, 1100., mu, field, prop);
  BOOST_REQUIRE(with && without);
  BOOST_CHECK_GT(std::abs(with->out.par[state::QOP]), std::abs(without->out.par[state::QOP]));
  // An explicit material replaces that of the session: without layers, the field-only result
  sand::material_map const none({});
  check_identical(s.propagate(in, 1100., mu, none), without);
}

// propagate_in_field ignores the material of the session: it is the field-only free propagate, with or without a
// material in the session. It accepts a massless particle (time of flight at beta = 1) and an electron, which the
// propagation through the material rejects.
BOOST_AUTO_TEST_CASE(propagate_in_field_ignores_the_material) {
  sand::material_map const mb(ten_layers());
  session with_material(field, mb, prop, cal, standard_daf());
  session without_material(field, test::no_material, prop, cal, standard_daf());
  auto const in = make_state();
  sand::particle const massless{0, "", 0., 1., ""};
  for (double z : {1100., -300.}) {
    check_identical(with_material.propagate_in_field(in, z, mu), propagate(in, z, mu, field, prop));
    check_identical(without_material.propagate_in_field(in, z, mu), propagate(in, z, mu, field, prop));
    check_identical(with_material.propagate_in_field(in, z, massless), propagate(in, z, massless, field, prop));
  }
  check_identical(with_material.propagate_in_field(in, 1100., electron), propagate(in, 1100., electron, field, prop));
  BOOST_CHECK_THROW(with_material.propagate(in, 1100., electron), std::invalid_argument);
  session unbound;
  BOOST_CHECK_THROW(unbound.propagate_in_field(in, 1100., mu), std::logic_error);
}

// Moving a session moves its field and settings; the source is left unbound.
BOOST_AUTO_TEST_CASE(move) {
  auto const in  = make_state();
  auto const ref = propagate(in, 1500., mu, field, prop);

  session a(field, test::no_material, prop, cal, standard_daf());
  session b(std::move(a));
  BOOST_CHECK(!a);
  BOOST_CHECK(static_cast<bool>(b));
  BOOST_CHECK_THROW(a.propagate(in, 1500., mu), std::logic_error);
  check_identical(b.propagate(in, 1500., mu), ref);

  session c; // a module member, unbound until the first event
  BOOST_CHECK(!c);
  c = std::move(b);
  BOOST_CHECK(!b);
  BOOST_CHECK(static_cast<bool>(c));
  BOOST_CHECK_EQUAL(c.calibration().t0, 12.);
  check_identical(c.propagate(in, 1500., mu), ref);
}

// The material moves with the session: the source is left unbound and without material, and the target
// propagates through the material as the original did.
BOOST_AUTO_TEST_CASE(move_with_material) {
  sand::material_map const mb(ten_layers());
  auto const in  = make_state();
  auto const ref = propagate(in, 1100., mu, field, mb, segment_radiation_lengths(mb, in, 1100.), prop);

  session a(field, mb, prop, cal, standard_daf());
  session b(std::move(a));
  BOOST_CHECK(!a);
  BOOST_CHECK_THROW(a.propagate(in, 1100., mu), std::logic_error);
  check_identical(b.propagate(in, 1100., mu), ref);

  session c;
  c = std::move(b);
  BOOST_CHECK(!b);
  check_identical(c.propagate(in, 1100., mu), ref);

  // A session with material assigned from one without: the material is replaced, not kept
  c = session(field, test::no_material, prop, cal, standard_daf());
  check_identical(c.propagate(in, 1100., mu), propagate(in, 1100., mu, field, prop));
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
