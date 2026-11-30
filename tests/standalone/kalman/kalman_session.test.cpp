#define BOOST_TEST_MODULE kalman_session
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

using namespace sand::tracker::kalman;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::standard_daf;
using sand::tracker::kalman::test::uniform_probe;

// A session holds a field probe, which is lookup state for one caller: like the probe, it is moved and not copied.
static_assert(!std::is_copy_constructible_v<session>, "a session must not be copyable");
static_assert(!std::is_copy_assignable_v<session>, "a session must not be copy-assignable");
static_assert(std::is_nothrow_move_constructible_v<session>, "a session must be movable");
static_assert(std::is_nothrow_move_assignable_v<session>, "a session must be move-assignable");

namespace {
  /// Calibration and Runge-Kutta settings of the tests: the library has no defaults, the tests set them.
  reco_calibration const cal{0.04, 180., 2.5, 12.};
  propagator_config const prop{20., 50.};

  /// A general field (three components) [T]
  sand::uniform_field const field(sand::dir_3d(0.6, 0.05, -0.02));

  state make_state() {
    state s;
    s.z        = 0.;
    s.par[X]   = 10.;
    s.par[Y]   = -20.;
    s.par[TX]  = 0.3;
    s.par[TY]  = -0.2;
    s.par[QOP] = -1. / 700.;
    s.par[T]   = 5.;
    for (unsigned int i = 0; i < s_dim; ++i) {
      s.cov(i, i) = 1e-2 * (i + 1);
    }
    s.cov(X, TX) = 1e-4;
    return s;
  }

  wire_geometry const wire{{-2000., -15., 500.}, {2000., -15., 500.}};

  /// The two propagations are identical, bit for bit
  void check_identical(const std::optional<propagation_result>& a, const std::optional<propagation_result>& b) {
    BOOST_REQUIRE(a && b);
    BOOST_CHECK_EQUAL(a->out.z, b->out.z);
    BOOST_CHECK_EQUAL(a->out.direction, b->out.direction);
    BOOST_CHECK_EQUAL(a->path_length, b->path_length);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(a->out.par[i], b->out.par[i]);
      for (unsigned int j = 0; j < s_dim; ++j) {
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
  BOOST_CHECK_THROW(s.wire_time(make_state(), wire, +1), std::logic_error);
  BOOST_CHECK_THROW(s.calibration(), std::logic_error);
  BOOST_CHECK_THROW(s.propagator_settings(), std::logic_error);
  BOOST_CHECK_THROW(s.daf_settings(), std::logic_error);
  // A session cannot be made with an unbound probe
  BOOST_CHECK_THROW(session(sand::field_probe(), prop, cal, standard_daf()), std::invalid_argument);
}

// A bound session keeps copies of the settings it was given.
BOOST_AUTO_TEST_CASE(bound) {
  reco_calibration c  = cal;
  propagator_config p = prop;
  daf_config d        = standard_daf();
  session const s(sand::field_probe(field), p, c, d);
  BOOST_CHECK(static_cast<bool>(s));
  c.t0_offset = 0.; // the session holds a copy
  p.max_step  = 1.;
  d.chi2_cut  = 1.;
  d.temperatures.clear();
  BOOST_CHECK_EQUAL(s.calibration().drift_velocity, 0.04);
  BOOST_CHECK_EQUAL(s.calibration().wire_velocity, 180.);
  BOOST_CHECK_EQUAL(s.calibration().time_resolution, 2.5);
  BOOST_CHECK_EQUAL(s.calibration().t0_offset, 12.);
  BOOST_CHECK_EQUAL(s.propagator_settings().max_step, 20.);
  BOOST_CHECK_EQUAL(s.propagator_settings().max_slope, 50.);
  BOOST_CHECK_EQUAL(s.daf_settings().chi2_cut, 9.);
  BOOST_CHECK(s.daf_settings().temperatures == standard_daf().temperatures);
}

// session.propagate must be the free propagate with a probe of the same field and the same settings: same code, so
// identical results, in both directions.
BOOST_AUTO_TEST_CASE(propagate_matches_free_function) {
  session s(sand::field_probe(field), prop, cal, standard_daf());
  sand::field_probe probe(field);
  auto const in = make_state();
  for (double z : {1500., -800.}) {
    check_identical(s.propagate(in, z, mu), propagate(in, z, mu, probe, prop));
  }
  // The field of the session is used: in another field the result differs
  uniform_probe other(0.6, 0., 0.);
  auto const a = s.propagate(in, 1500., mu);
  auto const b = propagate(in, 1500., mu, other.probe, prop);
  BOOST_REQUIRE(a && b);
  BOOST_CHECK_NE(a->out.par[X], b->out.par[X]);
}

// session.wire_time must be the free wire_time with the calibration of the session.
BOOST_AUTO_TEST_CASE(wire_time_matches_free_function) {
  session const s(sand::field_probe(field), prop, cal, standard_daf());
  auto st = make_state();
  st.z    = 500.;
  for (int side : {+1, -1}) {
    auto const a = s.wire_time(st, wire, side);
    auto const b = wire_time(st, wire, side, cal);
    BOOST_CHECK_EQUAL(a.value, b.value);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(a.H[i], b.H[i]);
    }
  }
}

// Moving a session moves its probe and settings; the source is left unbound, as a moved-from field_probe.
BOOST_AUTO_TEST_CASE(move) {
  sand::field_probe probe(field);
  auto const in  = make_state();
  auto const ref = propagate(in, 1500., mu, probe, prop);

  session a(sand::field_probe(field), prop, cal, standard_daf());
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
  BOOST_CHECK_EQUAL(c.calibration().t0_offset, 12.);
  check_identical(c.propagate(in, 1500., mu), ref);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
