#define BOOST_TEST_MODULE kalman_material
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/particle.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <vector>

using namespace sand::tracker::kalman;
using sand::tracker::kalman::test::alpha;
using sand::tracker::kalman::test::fixed_material;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::uniform_probe;

namespace {
  /// Runge-Kutta settings of the tests that do not need a specific step: the library has no defaults, the tests set
  /// them.
  propagator_config const prop{50., 1e3};

  state make_state(double x, double y, double tx, double ty, double qop, double t, int dir = +1) {
    state s;
    s.z         = 0.;
    s.par[X]    = x;
    s.par[Y]    = y;
    s.par[TX]   = tx;
    s.par[TY]   = ty;
    s.par[QOP]  = qop;
    s.par[T]    = t;
    s.direction = dir;
    return s;
  }

  /// Sternheimer parameters of graphite at 2.210 g/cm3 (PDG muon energy loss table, material 87).
  sand::density_effect const graphite_sternheimer{0.2076, 2.9532, -0.0090, 2.4817, 2.8926, 0.14};

  /// Graphite slab of the given thickness centred at z (PDG: X0 = 19.32 cm at 2.21 g/cm3, I = 78 eV).
  sand::material_layer graphite(double z, double thickness = 4.) {
    return {z, thickness, {"Graphite", 2.21, 193.2, 0.49955, 78e-6, graphite_sternheimer}};
  }

  /// Ten 4 mm graphite layers centred at z = sign * (100 i - 50), i = 1..10.
  std::vector<sand::material_layer> ten_layers(double sign = +1.) {
    std::vector<sand::material_layer> v;
    for (int i = 1; i <= 10; ++i) {
      v.push_back(graphite(sign * (100. * i - 50.)));
    }
    return v;
  }

  /// The two propagations are identical, bit for bit
  void check_identical(const std::optional<propagation_result>& a, const std::optional<propagation_result>& b) {
    BOOST_REQUIRE(a && b);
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

BOOST_AUTO_TEST_SUITE(material)

BOOST_AUTO_TEST_CASE(path_length_and_noise) {
  sand::material_layer const l = graphite(0., 4.);
  BOOST_CHECK_CLOSE(layer_path_length(l, 0.3, -0.4), 4. * std::sqrt(1.25), 1e-12);
  double const th = 1e-3, tx = 0.3, ty = -0.4, n2 = 1.25;
  auto const q = scattering_noise(th, tx, ty);
  BOOST_CHECK_CLOSE(q(TX, TX), th * th * (1. + tx * tx) * n2, 1e-12);
  BOOST_CHECK_CLOSE(q(TY, TY), th * th * (1. + ty * ty) * n2, 1e-12);
  BOOST_CHECK_CLOSE(q(TX, TY), th * th * tx * ty * n2, 1e-12);
  for (unsigned int i = 0; i < s_dim; ++i) {
    for (unsigned int j = 0; j < s_dim; ++j) {
      if ((i == TX || i == TY) && (j == TX || j == TY)) {
        continue;
      }
      BOOST_CHECK_EQUAL(q(i, j), 0.);
    }
  }
}

// Highland: 1 GeV/c muon through 1% of a radiation length.
BOOST_AUTO_TEST_CASE(highland) {
  double const x0 = 193.2;
  BOOST_CHECK_CLOSE(highland_theta0(1000., mu, 0.01 * x0, x0), 1.12e-3, 1.);
}

// The Bethe constant K = 4 pi N_A r_e^2 m_e c^2 derived from CLHEP against the PDG value 0.307075 MeV cm2/mol, given
// to six digits (half a unit of the last digit is 1.6e-6 relative).
BOOST_AUTO_TEST_CASE(bethe_constant_vs_pdg) {
  double const k_pdg = 0.307075 * CLHEP::MeV * CLHEP::cm2 / CLHEP::mole;
  BOOST_CHECK_CLOSE(s_bethe_k, k_pdg, 2e-4); // percent: relative 2e-6
}

// Bethe-Bloch for a muon in graphite, in MeV cm2/g.
BOOST_AUTO_TEST_CASE(bethe_bloch_graphite) {
  sand::material_layer const l = graphite(0.);
  auto per_g                   = [&](double p, const sand::material_layer& m) {
    return bethe_bloch(p, mu, m) * 10. / m.material.density;
  };
  sand::material_layer no_delta = l;
  no_delta.material.sternheimer = sand::density_effect{};
  // Reference value of the task, 300 MeV/c
  BOOST_CHECK_CLOSE(per_g(300., l), 1.75, 5.);
  // PDG table, ionisation column, at p = 286.8 and 391.7 MeV/c (the table includes small corrections beyond this
  // formula, hence 0.2%)
  BOOST_CHECK_CLOSE(per_g(286.8, l), 1.772, 0.2);
  BOOST_CHECK_CLOSE(per_g(391.7, l), 1.742, 0.2);
  // Without density effect: the same formula evaluated independently, which checks units and kinematics
  BOOST_CHECK_CLOSE(per_g(300., no_delta), 1.83871, 0.01);
}

// An alpha (|q| = 2): the charge enters Highland as |q| (factor and logarithm) and Bethe-Bloch as q^2, and the
// material step takes the momentum as |q| / |q/p|.
BOOST_AUTO_TEST_CASE(alpha_charge) {
  double const x0 = 193.2, t = 0.01, p = 8000.;
  double const beta = p / std::sqrt(p * p + alpha.mass * alpha.mass);
  particle_hypothesis const alpha_q1{alpha.mass, 1.}; // same mass, unit charge

  // Highland written out, with z = 2 and z = 1
  double const th2 = 13.6 / (beta * p) * 2. * std::sqrt(t) * (1. + 0.038 * std::log(t * 4. / (beta * beta)));
  double const th1 = 13.6 / (beta * p) * 1. * std::sqrt(t) * (1. + 0.038 * std::log(t / (beta * beta)));
  BOOST_CHECK_CLOSE(highland_theta0(p, alpha, t * x0, x0), th2, 1e-10);
  BOOST_CHECK_CLOSE(highland_theta0(p, alpha_q1, t * x0, x0), th1, 1e-10);

  // Bethe-Bloch: Tmax and delta depend on the mass and on beta gamma only, so the charge is a factor q^2
  sand::material_layer const l = graphite(0.);
  BOOST_CHECK_CLOSE(bethe_bloch(p, alpha, l), 4. * bethe_bloch(p, alpha_q1, l), 1e-12);
  // and against the formula written out without density effect, with the PDG constants (K = 0.307075 MeV cm2/mol,
  // me = 0.51099895 MeV): checks the factor q^2 and the units for an alpha
  sand::material_layer no_delta = l;
  no_delta.material.sternheimer = sand::density_effect{};
  double const me = 0.51099895, m = alpha.mass, e = std::sqrt(p * p + m * m);
  double const b2 = p * p / (e * e), bg2 = p * p / (m * m), g = e / m, r = me / m;
  double const tmax = 2. * me * bg2 / (1. + 2. * g * r + r * r);
  double const dedx_cm =
      0.307075 * 4. * 0.49955 * 2.21 / b2 * (0.5 * std::log(2. * me * bg2 * tmax / (78e-6 * 78e-6)) - b2);
  BOOST_CHECK_CLOSE(bethe_bloch(p, alpha, no_delta), dedx_cm / 10., 1e-4); // percent: relative 1e-6

  // Material step for an alpha with q/p = -2/p: the energy loss is the one at momentum p (thin layer: within 0.1%),
  // the new q/p is -2/p1 and the noise is Highland with |q| = 2 at the midpoint momentum.
  vector_t par;
  par[TX]        = 0.1;
  par[TY]        = -0.2;
  par[QOP]       = -2. / p;
  auto const res = material_step(par, l, alpha, +1);
  BOOST_REQUIRE(res);
  double const len = layer_path_length(l, par[TX], par[TY]);
  BOOST_CHECK_CLOSE(res->energy_change, -len * bethe_bloch(p, alpha, l), 0.1);
  double const e1 = e + res->energy_change, p1 = std::sqrt(e1 * e1 - m * m);
  BOOST_CHECK_CLOSE(res->par[QOP], -2. / p1, 1e-10);
  double const em = e + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
  auto const q = scattering_noise(highland_theta0(pm, alpha, len, l.material.radiation_length), par[TX], par[TY]);
  BOOST_CHECK_CLOSE(res->noise(TX, TX), q(TX, TX), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(TY, TY), q(TY, TY), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(TX, TY), q(TX, TY), 1e-10);
  // A unit charge with the same q/p has half the momentum, and loses more energy (lower beta)
  auto const unit = material_step(par, l, alpha_q1, +1);
  BOOST_REQUIRE(unit);
  BOOST_CHECK_CLOSE(unit->energy_change, -len * bethe_bloch(p / 2., alpha_q1, l), 0.1);
}

// material_step() rejects an invalid hypothesis, as propagate().
BOOST_AUTO_TEST_CASE(material_step_checks_hypothesis) {
  vector_t par;
  par[QOP]          = -1. / 500.;
  sand::material_layer const l = graphite(0.);
  double const qnan = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, 0.}, +1), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, -1.}, +1), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{-1., 1.}, +1), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{qnan, 1.}, +1), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, qnan}, +1), std::invalid_argument);
}

// Variance of the energy loss in a layer against the formulas written out with the PDG constants (K = 0.307075 MeV
// cm2/mol, me = 0.51099895 MeV), for a muon and a proton at momenta from kappa = xi / Tmax small (Landau-shaped loss)
// to kappa large (Gaussian loss). The constants of the library come from CLHEP: s_bethe_k agrees with the PDG value
// within 2e-6 (bethe_constant_vs_pdg), and Tmax, beta and the logarithm-free formulas carry that difference, hence a
// tolerance of 1e-5 relative.
BOOST_AUTO_TEST_CASE(energy_loss_variance_vs_formula) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  double const len             = 4.3; // mm, longer than the thickness as for an inclined track
  double const me = 0.51099895, k = 0.307075, z_over_a = 0.49955, rho = 2.21;
  struct particle_case {
    const char* name;
    particle_hypothesis hyp;
    double p;
  };
  for (auto const& c :
       {particle_case{"mu", mu, 200.}, particle_case{"mu", mu, 1000.}, particle_case{"mu", mu, 3000.},
        particle_case{"p", proton, 150.}, particle_case{"p", proton, 450.}, particle_case{"p", proton, 1100.}}) {
    double const m = c.hyp.mass, e = std::sqrt(c.p * c.p + m * m);
    double const b2 = c.p * c.p / (e * e), bg2 = c.p * c.p / (m * m), g = e / m, r = me / m;
    double const tmax = 2. * me * bg2 / (1. + 2. * g * r + r * r);
    double const xi   = 0.5 * k * z_over_a * rho * (len / 10.) / b2; // length in cm
    double const bohr = xi * tmax * (1. - 0.5 * b2);
    BOOST_TEST_MESSAGE(c.name << " p " << c.p << ": kappa " << xi / tmax << ", sigma Bohr " << std::sqrt(bohr)
                              << " MeV");
    BOOST_CHECK_CLOSE(max_energy_transfer(c.p, c.hyp), tmax, 1e-3); // percent
    BOOST_CHECK_CLOSE(landau_xi(c.p, c.hyp, l, len), xi, 1e-3);
    BOOST_CHECK_CLOSE(bohr_energy_variance(c.p, c.hyp, l, len), bohr, 1e-3);
    auto const loss = energy_loss_in_layer(c.p, c.hyp, l, len);
    BOOST_CHECK_EQUAL(loss.rate, bethe_bloch(c.p, c.hyp, l));
    BOOST_CHECK_EQUAL(loss.variance, bohr_energy_variance(c.p, c.hyp, l, len));
  }
  // xi has the factor q^2: an alpha has four times the xi of a unit charge with the same mass and momentum
  particle_hypothesis const alpha_q1{alpha.mass, 1.};
  BOOST_CHECK_CLOSE(landau_xi(8000., alpha, l, len), 4. * landau_xi(8000., alpha_q1, l, len), 1e-12);
  BOOST_CHECK_EQUAL(landau_xi(1000., mu, l, 0.), 0.);
}

// The noise of the material step: the scattering noise on the slopes, unchanged, and on q/p (d(q/p)/dE)^2 var(E) with
// both factors at the midpoint energy; nothing else.
BOOST_AUTO_TEST_CASE(material_step_qop_noise) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& hyp : {mu, proton}) {
    for (double qop : {-1. / 1000., 1. / 300.}) {
      vector_t par;
      par[TX]        = 0.2;
      par[TY]        = -0.3;
      par[QOP]       = qop;
      auto const res = material_step(par, l, hyp, +1);
      BOOST_REQUIRE(res);
      double const m = hyp.mass, p0 = 1. / std::abs(qop), e0 = std::sqrt(p0 * p0 + m * m);
      double const em = e0 + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
      double const len = layer_path_length(l, par[TX], par[TY]);
      double const q   = qop > 0 ? 1. : -1.;
      double const var = energy_loss_in_layer(pm, hyp, l, len).variance;
      BOOST_CHECK_GT(var, 0.);
      // em is the midpoint of the library to the last bits (E0 + E1)/2 against E0 + (E1 - E0)/2: 1e-10 relative
      BOOST_CHECK_CLOSE(res->energy_variance, var, 1e-8);
      double const dq_de = -q * em / (pm * pm * pm);
      BOOST_CHECK_CLOSE(res->noise(QOP, QOP), dq_de * dq_de * var, 1e-8);
      auto const scat = scattering_noise(highland_theta0(pm, hyp, len, l.material.radiation_length), par[TX], par[TY]);
      for (unsigned int i = 0; i < s_dim; ++i) {
        for (unsigned int j = 0; j < s_dim; ++j) {
          if (i == QOP && j == QOP) {
            continue;
          }
          BOOST_CHECK_EQUAL(res->noise(i, j), scat(i, j));
        }
      }
    }
  }
  // A straight track (q/p = 0) still gets no noise
  vector_t straight;
  auto const none = material_step(straight, l, mu, +1);
  BOOST_REQUIRE(none);
  BOOST_CHECK_EQUAL(none->noise(QOP, QOP), 0.);
  BOOST_CHECK_EQUAL(none->energy_variance, 0.);
}

// Through a layer, var(q/p) is the propagation of the input covariance with the Jacobian plus the new term: the field
// does not change q/p, so after the layer the term is added unchanged to F C F^T.
BOOST_AUTO_TEST_CASE(qop_variance_after_a_layer) {
  uniform_probe bf(0.6, 0.05, -0.02);
  fixed_material mb({graphite(500.)});
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < s_dim; ++i) {
    in.cov(i, i) = 1e-2 * (i + 1);
  }
  in.cov(QOP, QOP) = 1e-10;
  in.cov(TX, QOP)  = 1e-8;
  auto const res   = propagate(in, 1000., mu, bf.probe, mb.probe, prop);
  BOOST_REQUIRE(res);
  // the material step as the propagator does it, to get its noise
  auto const seg = propagate(in, 500., mu, bf.probe, prop);
  BOOST_REQUIRE(seg);
  auto const mat = material_step(seg->out.par, graphite(500.), mu, +1);
  BOOST_REQUIRE(mat);
  BOOST_CHECK_GT(mat->noise(QOP, QOP), 0.);
  sym_matrix_t const transported = ROOT::Math::Similarity(res->F, in.cov);
  // q/p is constant in the field, so the noise reaches the end plane unchanged; the difference of two numbers of order
  // 1e-10 computed in different orders, with the noise about 1e-14: tolerance 1e-6 relative on the noise
  BOOST_CHECK_CLOSE(res->out.cov(QOP, QOP) - transported(QOP, QOP), mat->noise(QOP, QOP), 1e-4);
}

// Forward and then backward through the same layers: the covariance grows by the same q/p noise in both directions
// (the noise is added, not subtracted, when the particle gains energy), for a particle moving along +z and -z.
BOOST_AUTO_TEST_CASE(qop_noise_both_directions) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& hyp : {mu, proton}) {
    vector_t par;
    par[TX]       = 0.1;
    par[TY]       = 0.2;
    par[QOP]      = 1. / 400.;
    auto const fw = material_step(par, l, hyp, +1);
    BOOST_REQUIRE(fw);
    auto const bw = material_step(fw->par, l, hyp, -1);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->noise(QOP, QOP), 0.);
    BOOST_CHECK_GT(bw->noise(QOP, QOP), 0.);
    // Same midpoint up to the convergence of the iteration (1e-14 of E): 1e-10 relative
    BOOST_CHECK_CLOSE(bw->noise(QOP, QOP), fw->noise(QOP, QOP), 1e-8);
    BOOST_CHECK_CLOSE(bw->energy_variance, fw->energy_variance, 1e-8);
  }
  // Same through the propagator, one layer, for both directions of motion. With zero input covariance, var(q/p) on
  // the end plane is the noise of the layer (the field does not change q/p): the forward pass, along the motion, and
  // the backward pass from its result, against the motion, give the same positive value.
  uniform_probe bf(0.6, 0., 0.);
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    fixed_material mb({graphite(0.5 * z1)});
    auto const in = make_state(0., 0., 0.1, -0.05, 1. / 400., 0., dir);
    auto const fw = propagate(in, z1, proton, bf.probe, mb.probe, prop);
    BOOST_REQUIRE(fw);
    auto back_in  = fw->out;
    back_in.cov   = sym_matrix_t();
    auto const bw = propagate(back_in, 0., proton, bf.probe, mb.probe, prop);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->out.cov(QOP, QOP), 0.);
    BOOST_CHECK_GT(bw->out.cov(QOP, QOP), 0.);
    BOOST_CHECK_CLOSE(bw->out.cov(QOP, QOP), fw->out.cov(QOP, QOP), 1e-8);
  }
}

// Sternheimer delta: zero when not set, continuous at x1, logarithmic above.
BOOST_AUTO_TEST_CASE(density_effect_parametrisation) {
  BOOST_CHECK_EQUAL(density_effect_delta(10., sand::density_effect{}), 0.);
  double const bg1 = std::pow(10., graphite_sternheimer.x1);
  BOOST_CHECK_CLOSE(density_effect_delta(bg1 * (1. - 1e-9), graphite_sternheimer),
                    density_effect_delta(bg1 * (1. + 1e-9), graphite_sternheimer), 1e-4);
  BOOST_CHECK_CLOSE(density_effect_delta(1e4, graphite_sternheimer), 2. * std::log(1e4) - 2.8926, 1e-9);
  BOOST_CHECK_GT(density_effect_delta(0.5, graphite_sternheimer), 0.); // conductor below x0
}

// With layers on both end planes and in between, a propagation and its reverse are inverse to each other, for both
// directions of motion: the state on a plane is downstream of its layer in both passes.
BOOST_AUTO_TEST_CASE(round_trip_with_layers_on_planes) {
  uniform_probe bf(0.6, 0.05, -0.02);
  propagator_config const pc{20., 1e3};
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    fixed_material mb({graphite(0.), graphite(0.5 * z1), graphite(z1)});
    auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0., dir);
    auto const fw = propagate(in, z1, mu, bf.probe, mb.probe, pc);
    BOOST_REQUIRE(fw);
    auto const bw = propagate(fw->out, 0., mu, bf.probe, mb.probe, pc);
    BOOST_REQUIRE(bw);
    for (unsigned int i = 0; i < s_dim; ++i) {
      if (i == QOP) {
        BOOST_CHECK_CLOSE(bw->out.par[i], in.par[i], 1e-4); // percent: relative 1e-6
      } else {
        BOOST_CHECK_SMALL(bw->out.par[i] - in.par[i], 1e-7);
      }
    }
    // The layer on the starting plane of the forward pass is not crossed: same result without it
    fixed_material without_first({graphite(0.5 * z1), graphite(z1)});
    auto const no_first = propagate(in, z1, mu, bf.probe, without_first.probe, pc);
    BOOST_REQUIRE(no_first);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(no_first->out.par[i], fw->out.par[i]);
    }
  }
}

// Forward through several layers and back gives the initial q/p; a backward-moving particle propagated towards
// smaller z loses energy.
BOOST_AUTO_TEST_CASE(energy_loss_direction) {
  uniform_probe bf(0.6, 0., 0.);
  fixed_material mb(ten_layers());
  auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0.);
  auto const fw = propagate(in, 1100., mu, bf.probe, mb.probe, prop);
  BOOST_REQUIRE(fw);
  BOOST_CHECK_GT(std::abs(fw->out.par[QOP]), std::abs(in.par[QOP])); // lost momentum
  BOOST_CHECK_LT(fw->out.par[QOP], 0.);                              // kept the charge sign
  auto const bw = propagate(fw->out, 0., mu, bf.probe, mb.probe, prop);
  BOOST_REQUIRE(bw);
  BOOST_CHECK_CLOSE(bw->out.par[QOP], in.par[QOP], 1e-4); // percent: relative 1e-6

  fixed_material mb_neg(ten_layers(-1.));
  auto const back_in = make_state(0., 0., 0.1, 0.1, 1. / 500., 0., -1);
  auto const back    = propagate(back_in, -1100., mu, bf.probe, mb_neg.probe, prop);
  BOOST_REQUIRE(back);
  BOOST_CHECK_GT(std::abs(back->out.par[QOP]), std::abs(back_in.par[QOP]));
  BOOST_CHECK_GT(back->out.par[QOP], 0.);
  // Same particle, propagated against its motion towards larger z: it gains energy.
  fixed_material forward_layers(ten_layers());
  auto const against = propagate(back_in, 1100., mu, bf.probe, forward_layers.probe, prop);
  BOOST_REQUIRE(against);
  BOOST_CHECK_LT(std::abs(against->out.par[QOP]), std::abs(back_in.par[QOP]));
}

// A slow muon stops in a thick layer: no result.
BOOST_AUTO_TEST_CASE(stopping_particle) {
  uniform_probe bf(0.6, 0., 0.);
  fixed_material mb({graphite(50., 100.)});
  BOOST_CHECK(!propagate(make_state(0., 0., 0., 0., 1. / 50., 0.), 200., mu, bf.probe, mb.probe, prop));
  BOOST_CHECK(propagate(make_state(0., 0., 0., 0., 1. / 500., 0.), 200., mu, bf.probe, mb.probe, prop));
}

// With no layers crossed the result is the field-only one, bit for bit.
BOOST_AUTO_TEST_CASE(empty_budget) {
  uniform_probe bf(0.6, 0.05, -0.02);
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < s_dim; ++i) {
    in.cov(i, i) = 0.1 * (i + 1);
  }
  in.cov(X, TX) = 0.01;
  fixed_material empty({});
  fixed_material outside({graphite(-50.), graphite(0.), graphite(2000.)});
  auto const ref = propagate(in, 1500., mu, bf.probe, prop);
  BOOST_REQUIRE(ref);
  for (auto* mb : {&empty, &outside}) {
    auto const res = propagate(in, 1500., mu, bf.probe, mb->probe, prop);
    BOOST_REQUIRE(res);
    BOOST_CHECK_EQUAL(res->path_length, ref->path_length);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(res->out.par[i], ref->out.par[i]);
      for (unsigned int j = 0; j < s_dim; ++j) {
        BOOST_CHECK_EQUAL(res->out.cov(i, j), ref->out.cov(i, j));
        BOOST_CHECK_EQUAL(res->F(i, j), ref->F(i, j));
      }
    }
  }
}

// Jacobian with field and material against central finite differences, for a particle moving along +z and -z, and
// for propagation along and against the motion: a muon, and an alpha (|q| = 2), for which the q/p row of the material
// step uses p = |q| / |q/p|.
BOOST_AUTO_TEST_CASE(jacobian_vs_finite_differences) {
  uniform_probe bf(0.6, 0.05, -0.02);
  propagator_config const pc{10., 1e3};
  struct particle_case {
    const char* name;
    particle_hypothesis hyp;
    double qop;
  };
  for (auto const& pcase : {particle_case{"mu", mu, -1. / 400.}, particle_case{"alpha", alpha, -2. / 8000.}}) {
    for (int dir : {+1, -1}) {
      for (int along : {+1, -1}) {
        double const z = dir * along * 1200.;
        fixed_material mb(ten_layers(dir * along));
        auto const in  = make_state(10., -20., 0.3, -0.2, pcase.qop, 5., dir);
        auto const ref = propagate(in, z, pcase.hyp, bf.probe, mb.probe, pc);
        BOOST_REQUIRE(ref);
        double const eps[s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
        for (unsigned int j = 0; j < s_dim; ++j) {
          auto up = in, dn = in;
          up.par[j] += eps[j];
          dn.par[j] -= eps[j];
          auto const ru = propagate(up, z, pcase.hyp, bf.probe, mb.probe, pc);
          auto const rd = propagate(dn, z, pcase.hyp, bf.probe, mb.probe, pc);
          BOOST_REQUIRE(ru && rd);
          for (unsigned int i = 0; i < s_dim; ++i) {
            double const fd    = (ru->out.par[i] - rd->out.par[i]) / (2. * eps[j]);
            double const scale = std::max(1., std::abs(fd));
            BOOST_CHECK_MESSAGE(std::abs(ref->F(i, j) - fd) < 1e-4 * scale,
                                pcase.name << " dir " << dir << " along " << along << " F(" << i << "," << j
                                           << ") = " << ref->F(i, j) << " vs " << fd);
          }
        }
      }
    }
  }
}

// Toy Monte Carlo: true tracks scattered at each layer with the Highland angle, and with the mean energy loss plus a
// Gaussian fluctuation of variance energy_variance; the library propagates the mean state with its covariance. The
// pulls at the end must be standard normal, q/p included: a 1 GeV/c muon (kappa about 1e-3) and a 600 MeV/c proton
// (kappa about 0.5). The energy fluctuations use their own random sequence, so the
// scattering of the muon is the same as without them.
BOOST_AUTO_TEST_CASE(toy_pulls) {
  using sand::tracker::kalman::test::proton;
  uniform_probe bf(0.6, 0., 0.);
  auto const layers = ten_layers();
  fixed_material mb(layers);
  double const z_end = 1100.;
  struct particle_case {
    const char* name;
    particle_hypothesis hyp;
    double qop;
  };
  for (auto const& pc : {particle_case{"mu", mu, -1. / 1000.}, particle_case{"p", proton, 1. / 600.}}) {
    auto const in   = make_state(0., 0., 0.1, -0.05, pc.qop, 0.);
    auto const mean = propagate(in, z_end, pc.hyp, bf.probe, mb.probe, prop);
    BOOST_REQUIRE(mean);

    std::mt19937 rng(4242), rng_energy(4343);
    std::normal_distribution<double> g(0., 1.), g_energy(0., 1.); // separate objects: each caches a deviate
    int const n                = 2000;
    unsigned int const idx[5]  = {X, Y, TX, TY, QOP};
    char const* const names[5] = {"x", "y", "tx", "ty", "q/p"};
    double sum[5] = {0, 0, 0, 0, 0}, sum2[5] = {0, 0, 0, 0, 0};
    double const m = pc.hyp.mass, q = pc.qop > 0 ? 1. : -1.;
    for (int k = 0; k < n; ++k) {
      state truth = in;
      for (auto const& l : layers) {
        auto const r = propagate(truth, l.z, pc.hyp, bf.probe, prop);
        BOOST_REQUIRE(r);
        auto const ms = material_step(r->out.par, l, pc.hyp, +1);
        BOOST_REQUIRE(ms);
        truth     = r->out;
        truth.par = ms->par;
        // Correlated Gaussian kick on (tx, ty) with covariance Q, by Cholesky decomposition
        double const a = ms->noise(TX, TX), b = ms->noise(TX, TY), c = ms->noise(TY, TY);
        double const l11 = std::sqrt(a), l21 = b / l11, l22 = std::sqrt(c - l21 * l21);
        double const g1 = g(rng), g2 = g(rng);
        truth.par[TX] += l11 * g1;
        truth.par[TY] += l21 * g1 + l22 * g2;
        // Fluctuation of the energy after the layer
        double const p1 = 1. / std::abs(truth.par[QOP]);
        double const e1 = std::sqrt(p1 * p1 + m * m) + std::sqrt(ms->energy_variance) * g_energy(rng_energy);
        truth.par[QOP]  = q / std::sqrt(e1 * e1 - m * m);
      }
      auto const end = propagate(truth, z_end, pc.hyp, bf.probe, prop);
      BOOST_REQUIRE(end);
      for (int i = 0; i < 5; ++i) {
        double const pull = (end->out.par[idx[i]] - mean->out.par[idx[i]]) / std::sqrt(mean->out.cov(idx[i], idx[i]));
        sum[i] += pull;
        sum2[i] += pull * pull;
      }
    }
    for (int i = 0; i < 5; ++i) {
      double const mean_pull = sum[i] / n;
      double const rms       = std::sqrt(sum2[i] / n - mean_pull * mean_pull);
      BOOST_TEST_MESSAGE(pc.name << " pull " << names[i] << ": mean " << mean_pull << " width " << rms);
      BOOST_CHECK_SMALL(mean_pull, 0.1);
      BOOST_CHECK_GT(rms, 0.9);
      BOOST_CHECK_LT(rms, 1.1);
    }
  }
}

// session.propagate with a material budget must be the free propagate with a probe of the same field and the settings
// of the session. It replaces engine.propagate with material of the old API: the engine no longer propagates.
BOOST_AUTO_TEST_CASE(session_propagate_with_material) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0.05, -0.02));
  propagator_config const pc{20., 1e3};
  reco_calibration const cal{0.04, 180., 2.5, 12.};
  session kf(sand::field_probe(field), pc, cal, test::standard_daf());
  sand::field_probe probe(field);
  fixed_material mb(ten_layers());
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < s_dim; ++i) {
    in.cov(i, i) = 1e-2 * (i + 1);
  }
  for (double z : {1100., -300.}) {
    check_identical(kf.propagate(in, z, mu, mb.probe), propagate(in, z, mu, probe, mb.probe, pc));
  }
  // The material is used: through the ten layers the momentum and the covariance differ from the field-only result.
  auto const with    = kf.propagate(in, 1100., mu, mb.probe);
  auto const without = kf.propagate(in, 1100., mu);
  BOOST_REQUIRE(with && without);
  BOOST_CHECK_GT(std::abs(with->out.par[QOP]), std::abs(without->out.par[QOP]));
  BOOST_CHECK_GT(with->out.cov(TX, TX), without->out.cov(TX, TX));
  // and the step of the session: with another step the result differs (Runge-Kutta truncation).
  auto const coarse = propagate(in, 1100., mu, probe, mb.probe, {200., 1e3});
  BOOST_REQUIRE(coarse);
  BOOST_CHECK_NE(coarse->out.par[Y], with->out.par[Y]);
  // An unbound session throws, with material too
  session unbound;
  BOOST_CHECK_THROW(unbound.propagate(in, 1100., mu, mb.probe), std::logic_error);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
