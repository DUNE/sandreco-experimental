#define BOOST_TEST_MODULE kalman_propagator
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <tracker_kalman/propagation.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

using namespace sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
using sand::tracker::kalman::test::alpha;
using sand::tracker::kalman::test::momentum_of;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::proton;

namespace {
  /// p [MeV] = kappa * B [T] * R [mm], as in the propagator
  double constexpr kappa = CLHEP::c_light * CLHEP::tesla;

  /// Largest Runge-Kutta step of the tests that do not study it [mm]
  double constexpr max_step = 10.;

  state make_state(double x, double y, double tx, double ty, double qop, double t, int dir = +1) {
    state s;
    s.z         = 0.;
    s.par[state::X]   = x;
    s.par[state::Y]   = y;
    s.par[state::TX]  = tx;
    s.par[state::TY]  = ty;
    s.par[state::QOP] = qop;
    s.par[state::T]   = t;
    s.motion          = dir > 0 ? z_direction::downstream : z_direction::upstream;
    return s;
  }
} // namespace

BOOST_AUTO_TEST_SUITE(propagator)

// The named accessors of the state read par and z, bit for bit.
BOOST_AUTO_TEST_CASE(state_accessors) {
  auto in = make_state(10.5, -20.25, 0.3, -0.2, -1. / 700., 5.125, -1);
  in.z    = 123.5;
  BOOST_CHECK_EQUAL(in.x(), in.par[state::X]);
  BOOST_CHECK_EQUAL(in.y(), in.par[state::Y]);
  BOOST_CHECK_EQUAL(in.tx(), in.par[state::TX]);
  BOOST_CHECK_EQUAL(in.ty(), in.par[state::TY]);
  BOOST_CHECK_EQUAL(in.qop(), in.par[state::QOP]);
  BOOST_CHECK_EQUAL(in.t(), in.par[state::T]);
  BOOST_CHECK_EQUAL(in.position().x(), 10.5);
  BOOST_CHECK_EQUAL(in.position().y(), -20.25);
  BOOST_CHECK_EQUAL(in.position().z(), 123.5);
  BOOST_CHECK_EQUAL(in.x(), 10.5);
  BOOST_CHECK_EQUAL(in.qop(), -1. / 700.);
  BOOST_CHECK_EQUAL(in.t(), 5.125);
}

// A track starting along z in a field along x stays in the yz plane and follows a circle of radius
// R = p_{perp} / (kappa |q| B), with p_{perp} the momentum component perpendicular to the field: here the track is
// perpendicular to the field, so p_{perp} = p, and |q| = 1. For a negative charge the force q v x B points towards -y.
BOOST_AUTO_TEST_CASE(helix_in_uniform_field) {
  double const p = 1000., B = 0.6, z1 = 2000.;
  sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
  for (int q : {-1, +1}) {
    auto const in  = make_state(0., 0., 0., 0., q / p, 0.);
    auto const res = detail::propagate_to_plane_without_material(in, z1, mu, bf, 10.);
    BOOST_REQUIRE(res);
    double const R    = p / (kappa * std::abs(q) * B); // p_{perp} = p
    double const root = std::sqrt(R * R - z1 * z1);
    double const y    = q * (R - root);
    double const ty   = q * z1 / root;
    double const s    = R * std::asin(z1 / R);
    double const beta = p / std::sqrt(p * p + mu.mass * mu.mass);
    BOOST_CHECK_SMALL(res->state.par[state::X], 1e-9);
    BOOST_CHECK_CLOSE(res->state.par[state::Y], y, 1e-6);
    BOOST_CHECK_CLOSE(res->state.par[state::TY], ty, 1e-6);
    BOOST_CHECK_CLOSE(res->state.par[state::T], s / (beta * CLHEP::c_light), 1e-6);
  }
}

// An alpha (|q| = 2) along z in a field along x follows a circle of radius R = p / (kappa |q| B), with q/p = 2/p in the
// state: the curvature depends on q/p only. Its time of flight needs 1/beta = E/p = sqrt(1 + m^2/p^2), that is
// sqrt(1 + (m/|q|)^2 (q/p)^2), and its momentum is |q| / |q/p|. Both are compared with the exact kinematics.
BOOST_AUTO_TEST_CASE(alpha_time_of_flight_and_momentum) {
  auto const he = alpha; // built from its mass, see kalman_test_helpers.hpp
  BOOST_CHECK_EQUAL(he.charge, 2.);
  BOOST_CHECK_CLOSE(he.mass, 3727.3794118, 1e-12);
  double const p = 1000., B = 0.6, z1 = 2000., q = +2.;
  sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
  auto const in = make_state(0., 0., 0., 0., q / p, 0.);
  BOOST_CHECK_CLOSE(momentum_of(in, he), p, 1e-12);
  BOOST_CHECK_CLOSE(momentum_of(in, mu), p / 2., 1e-12); // the same q/p read as a unit charge
  auto const res = detail::propagate_to_plane_without_material(in, z1, he, bf, 10.);
  BOOST_REQUIRE(res);
  double const R    = p / (kappa * q * B);
  double const root = std::sqrt(R * R - z1 * z1);
  double const s    = R * std::asin(z1 / R);
  double const beta = p / std::sqrt(p * p + he.mass * he.mass);
  BOOST_CHECK_CLOSE(res->state.par[state::Y], R - root, 1e-6);
  BOOST_CHECK_CLOSE(res->state.par[state::TY], z1 / root, 1e-6);
  BOOST_CHECK_CLOSE(res->state.par[state::T], s / (beta * CLHEP::c_light), 1e-6);
  BOOST_CHECK_CLOSE(momentum_of(res->state, he), p, 1e-12);
  // The unit-charge formula sqrt(1 + m^2 (q/p)^2) would give a time about twice as long for this alpha
  double const beta_unit = 1. / std::sqrt(1. + he.mass * he.mass * (q / p) * (q / p));
  BOOST_CHECK_GT(s / (beta_unit * CLHEP::c_light) / res->state.par[state::T], 1.9);
  // The mass and |q| enter only as m/|q|: an alpha and a unit charge of mass m/2 have the same time of flight
  auto const half =
      detail::propagate_to_plane_without_material(in, z1, sand::particle{0, "", he.mass / 2., 1., ""}, bf, 10.);
  BOOST_REQUIRE(half);
  BOOST_CHECK_CLOSE(half->state.par[state::T], res->state.par[state::T], 1e-12);
  BOOST_CHECK_CLOSE(half->state.par[state::Y], res->state.par[state::Y], 1e-12);
}

// The analytic A = dphi/dx of detail::derivatives(), element by element, against central differences of phi, for a
// general field (three components), both directions, a unit charge and an alpha. The columns of x, y and t and the row
// of q/p are exactly zero: phi does not depend on x, y, t once the field gradients are neglected, and q/p is constant.
BOOST_AUTO_TEST_CASE(derivatives_vs_finite_differences) {
  std::mt19937 rng(4321);
  std::uniform_real_distribution<double> u(-1., 1.);
  sand::particle const hyps[] = {mu, alpha, proton};
  for (int n = 0; n < 200; ++n) {
    state::vector_t s;
    s[state::X]   = 1000. * u(rng);
    s[state::Y]   = 1000. * u(rng);
    s[state::TX]  = u(rng);
    s[state::TY]  = u(rng);
    s[state::QOP] = u(rng) / 200.; // |p| down to 200 MeV for |q| = 1
    s[state::T]   = 10. * u(rng);
    // Braces: the three draws in this order
    sand::dir_3d const b{0.6 + 0.2 * u(rng), 0.2 * u(rng), 0.2 * u(rng)};
    int const sigma = n % 2 ? +1 : -1;
    auto const& particle = hyps[n % 3];
    state::vector_t f;
    state::matrix_t A;
    detail::derivatives(s, sigma, particle, b, f, A);
    double const eps[state::s_dim] = {1e-2, 1e-2, 1e-6, 1e-6, 1e-9, 1e-3};
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      state::vector_t up = s, dn = s, fu, fd;
      state::matrix_t Au, Ad;
      up[j] += eps[j];
      dn[j] -= eps[j];
      detail::derivatives(up, sigma, particle, b, fu, Au);
      detail::derivatives(dn, sigma, particle, b, fd, Ad);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        double const num = (fu[i] - fd[i]) / (2. * eps[j]);
        if (j == state::X || j == state::Y || j == state::T || i == state::QOP) {
          BOOST_CHECK_EQUAL(A(i, j), 0.);
          BOOST_CHECK_EQUAL(num, 0.);
          continue;
        }
        // Truncation error of order eps^2, rounding of order 1e-16 |f| / eps
        double const tol = 1e-6 * std::abs(A(i, j)) + 1e-15 * std::max(1., std::abs(f[i])) / eps[j];
        BOOST_CHECK_MESSAGE(std::abs(A(i, j) - num) <= tol,
                            "A(" << i << "," << j << ") = " << A(i, j) << " vs " << num << " (m " << particle.mass
                                 << ", |q| " << std::abs(particle.charge) << ", sigma " << sigma << ")");
      }
    }
  }
}

// Propagating forward and back must return to the start, and the two Jacobians must be inverse to each other.
BOOST_AUTO_TEST_CASE(round_trip) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  auto const in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  auto const fw = detail::propagate_to_plane_without_material(in, 1500., mu, bf, 20.);
  BOOST_REQUIRE(fw);
  auto const bw = detail::propagate_to_plane_without_material(fw->state, 0., mu, bf, 20.);
  BOOST_REQUIRE(bw);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    BOOST_CHECK_SMALL(bw->state.par[i] - in.par[i], 1e-7);
  }
  // The Jacobian carries the Runge-Kutta truncation error, of order 1e-5 with 20 mm steps over 1.5 m
  state::matrix_t const prod = bw->jacobian * fw->jacobian;
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      BOOST_CHECK_SMALL(prod(i, j) - (i == j ? 1. : 0.), 1e-4);
    }
  }
}

// The integrated Jacobian must agree with finite differences of the propagation.
BOOST_AUTO_TEST_CASE(jacobian_vs_finite_differences) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  for (int dir : {+1, -1}) {
    auto const in  = make_state(10., -20., 0.3, -0.2, -1. / 400., 5., dir);
    double const z = dir > 0 ? 1200. : -1200.;
    auto const ref = detail::propagate_to_plane_without_material(in, z, mu, bf, 10.);
    BOOST_REQUIRE(ref);
    double const eps[state::s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      auto up = in, dn = in;
      up.par[j] += eps[j];
      dn.par[j] -= eps[j];
      auto const ru = detail::propagate_to_plane_without_material(up, z, mu, bf, 10.);
      auto const rd = detail::propagate_to_plane_without_material(dn, z, mu, bf, 10.);
      BOOST_REQUIRE(ru && rd);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        double const fd    = (ru->state.par[i] - rd->state.par[i]) / (2. * eps[j]);
        double const scale = std::max(1., std::abs(fd));
        BOOST_CHECK_MESSAGE(std::abs(ref->jacobian(i, j) - fd) < 1e-4 * scale,
                            "dir " << dir << " F(" << i << "," << j << ") = " << ref->jacobian(i, j) << " vs " << fd);
      }
    }
  }
}

// A negative particle moving along +z in a field along x is pushed towards -y; moving along -z it is pushed towards
// +y. After the same path length the two are mirror images: y changes sign, dy/dz does not, and both are later in time.
BOOST_AUTO_TEST_CASE(backward_moving_particle) {
  double const p = 1000., B = 0.6;
  sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
  auto const fwd =
      detail::propagate_to_plane_without_material(make_state(0., 0., 0., 0., -1. / p, 0., +1), 1000., mu, bf, max_step);
  auto const bwd = detail::propagate_to_plane_without_material(make_state(0., 0., 0., 0., -1. / p, 0., -1), -1000., mu,
                                                               bf, max_step);
  BOOST_REQUIRE(fwd && bwd);
  BOOST_CHECK_LT(fwd->state.par[state::Y], 0.);
  BOOST_CHECK_CLOSE(fwd->state.par[state::Y], -bwd->state.par[state::Y], 1e-6);
  BOOST_CHECK_CLOSE(fwd->state.par[state::TY], bwd->state.par[state::TY], 1e-6);
  BOOST_CHECK_GT(bwd->state.par[state::T], 0.);
  BOOST_CHECK_CLOSE(fwd->state.par[state::T], bwd->state.par[state::T], 1e-9);
}

// In a non-uniform field the propagator must still be a fourth-order Runge-Kutta: halving the step divides the error by
// about 2^4 = 16. This needs the field at the position of every stage: reusing the field of stage 2 for stage 3 (whose
// position differs by order h^2) makes the scheme second order, with a ratio of 4. The field has a strong gradient
// across the track (it doubles over 500 mm in y), so that the effect is well above rounding; the field gradients are
// neglected only in the Jacobian, not in the state.
BOOST_AUTO_TEST_CASE(fourth_order_in_non_uniform_field) {
  // A test field derived from sand::magnetic_field: along x, linear in y
  struct gradient_field : sand::magnetic_field {
    sand::dir_3d at(const sand::pos_3d& p) const override { return sand::dir_3d(0.6 * (1. + p.Y() / 500.), 0., 0.); }
    std::string description() const override { return "test field 0.6 (1 + y / 500 mm) T along x"; }
  } const gf;
  auto const in  = make_state(0., 0., 0.2, 0.1, -1. / 300., 0.);
  auto const ref = detail::propagate_to_plane_without_material(in, 1000., mu, gf, 0.25);
  BOOST_REQUIRE(ref);
  double err[3];
  double const steps[3] = {100., 50., 25.};
  for (int i = 0; i < 3; ++i) {
    auto const r = detail::propagate_to_plane_without_material(in, 1000., mu, gf, steps[i]);
    BOOST_REQUIRE(r);
    err[i] = std::abs(r->state.par[state::Y] - ref->state.par[state::Y]);
  }
  BOOST_TEST_MESSAGE("error on y for steps 100, 50, 25 mm: " << err[0] << ", " << err[1] << ", " << err[2] << " mm");
  BOOST_CHECK_GT(err[0] / err[1], 12.);
  BOOST_CHECK_GT(err[1] / err[2], 12.);
  BOOST_CHECK_LT(err[1] / err[2], 20.);
}

// A straight track (q/p = 0) has 1/beta = sqrt(1 + m^2 (q/p)^2) = 1: the time of flight is the path length over c and
// does not depend on the mass hypothesis.
BOOST_AUTO_TEST_CASE(straight_track_time_independent_of_mass) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  auto const in  = make_state(0., 0., 0.3, -0.4, 0., 2.);
  auto const rmu = detail::propagate_to_plane_without_material(in, 1000., mu, bf, max_step);
  auto const rpr = detail::propagate_to_plane_without_material(in, 1000., proton, bf, max_step);
  BOOST_REQUIRE(rmu && rpr);
  double const length = 1000. * std::sqrt(1. + 0.3 * 0.3 + 0.4 * 0.4);
  BOOST_CHECK_CLOSE(rmu->state.par[state::T], 2. + length / CLHEP::c_light, 1e-9);
  BOOST_CHECK_EQUAL(rmu->state.par[state::T], rpr->state.par[state::T]);
  BOOST_CHECK_EQUAL(rmu->jacobian(state::T, state::QOP), rpr->jacobian(state::T, state::QOP));
}

// Relations of docs/kalman/conventions.md, section "Relation to the helix parametrisation", between the state and
// the helix parameters (x, y, 1/R~, tan lambda_dip, phi_h) in a uniform field along x, Bx > 0. The helix is
//   z = zc + R cos phi_h,  y = yc + R sin phi_h,  x = x0 + sign(q) R tan(lambda_dip) (phi_h - phi_h0),
// travelled with phi_h increasing for a positive charge. The state built from the helix parameters is propagated with
// the Runge-Kutta propagator to another point of the helix and compared with it; the inverse relations, |v| and the
// momentum are checked too. The same q/p gives the same trajectory for a unit charge and for an alpha.
BOOST_AUTO_TEST_CASE(helix_parametrisation) {
  double const B = 0.6, R = 2000., x0 = 100., zc = 300., yc = -50., dphi = 0.3;
  sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
  for (auto const& particle : {mu, alpha}) {
    for (int sq : {+1, -1}) {
      for (double tl : {0.4, -0.7, 0.}) {
        for (double phi0 : {-CLHEP::halfpi + 0.4, CLHEP::halfpi - 0.5, -2.5, 2.2}) {
          double const cl     = 1. / std::sqrt(1. + tl * tl); // cos lambda_dip
          double const inv_Rt = sq / R;                       // signed curvature 1/R~, sign of q for Bx > 0
          // State from the helix parameters
          state in;
          in.z         = zc + R * std::cos(phi0);
          in.par[state::X]   = x0;
          in.par[state::Y]   = yc + R * std::sin(phi0);
          in.par[state::TX]  = -sq * tl / std::sin(phi0);
          in.par[state::TY]  = -std::cos(phi0) / std::sin(phi0);
          in.par[state::QOP] = cl * inv_Rt / (kappa * B);
          in.par[state::T]   = 0.;
          in.motion          = -sq * std::sin(phi0) > 0 ? z_direction::downstream : z_direction::upstream;
          // p_perp = kappa |q| B R and p = p_perp / cos lambda_dip
          BOOST_CHECK_CLOSE(momentum_of(in, particle), kappa * std::abs(particle.charge) * B * R / cl, 1e-10);
          // |v| = 1 / (cos lambda_dip |sin phi_h|)
          double const nv =
              std::sqrt(1. + in.par[state::TX] * in.par[state::TX] + in.par[state::TY] * in.par[state::TY]);
          BOOST_CHECK_CLOSE(nv, 1. / (cl * std::abs(std::sin(phi0))), 1e-10);
          // Propagate to the point of the helix at phi_h1
          double const phi1 = phi0 + sq * dphi;
          double const z1   = zc + R * std::cos(phi1);
          auto const res    = detail::propagate_to_plane_without_material(in, z1, particle, bf, 5.);
          BOOST_REQUIRE(res);
          auto const& o = res->state.par;
          BOOST_CHECK_SMALL(o[state::X] - (x0 + R * tl * dphi), 1e-5); // 10 nm: Runge-Kutta truncation with 5 mm steps
          BOOST_CHECK_SMALL(o[state::Y] - (yc + R * std::sin(phi1)), 1e-5);
          BOOST_CHECK_SMALL(o[state::TX] - (-sq * tl / std::sin(phi1)), 1e-8);
          BOOST_CHECK_SMALL(o[state::TY] - (-std::cos(phi1) / std::sin(phi1)), 1e-8);
          // Inverse relations on the propagated state: sigma, tan lambda_dip, phi_h, 1/R~
          int const sg = sign(res->state.motion);
          BOOST_CHECK_EQUAL(sg, sign(in.motion));
          int const s_rot = o[state::QOP] * B > 0 ? +1 : -1;
          BOOST_CHECK_EQUAL(s_rot, sq);
          double const tl_back  = sg * o[state::TX] / std::sqrt(1. + o[state::TY] * o[state::TY]);
          double const phi_back = std::atan2(-s_rot * sg, s_rot * sg * o[state::TY]);
          double const cl_back  = 1. / std::sqrt(1. + tl_back * tl_back);
          BOOST_CHECK_SMALL(tl_back - tl, 1e-8);
          BOOST_CHECK_SMALL(std::remainder(phi_back - phi1, CLHEP::twopi), 1e-8);
          BOOST_CHECK_CLOSE(o[state::QOP] * kappa * B / cl_back, inv_Rt, 1e-6);
        }
      }
    }
  }
}

// A massless particle is valid: time of flight at beta = 1
BOOST_AUTO_TEST_CASE(massless_particle) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  auto const in = make_state(0., 0., 0.1, 0.1, -1. / 1000., 0.);
  BOOST_CHECK(detail::propagate_to_plane_without_material(in, 100., sand::particle{0, "", 0., 1., ""}, bf, max_step));
}

// A slope above s_max_slope is a failure of the propagation: a straight track (q/p = 0) keeps its slope, so the limit
// is seen on both sides.
BOOST_AUTO_TEST_CASE(slope_limit) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  BOOST_CHECK(detail::propagate_to_plane_without_material(make_state(0., 0., 0., 0.9 * s_max_slope, 0., 0.), 10., mu,
                                                          bf, max_step));
  BOOST_CHECK(!detail::propagate_to_plane_without_material(make_state(0., 0., 0., 1.1 * s_max_slope, 0., 0.), 10., mu,
                                                           bf, max_step));
  BOOST_CHECK(!detail::propagate_to_plane_without_material(make_state(0., 0., -1.1 * s_max_slope, 0., 0., 0.), 10., mu,
                                                           bf, max_step));
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
