#define BOOST_TEST_MODULE kalman_material
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <kalman_engine/kalman/material.hpp>
#include <kalman_engine/kalman/measurement.hpp>
#include <kalman_engine/kalman/propagator.hpp>
#include <kalman_engine/kalman/session.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
using sand::tracker::kalman::test::alpha;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::t_tracker;

namespace {
  /// Runge-Kutta settings of the tests that do not need a specific step: the library has no defaults, the tests set
  /// them.
  propagator_config const prop{50., 1e3};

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
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(a->out.par[i], b->out.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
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
  BOOST_CHECK_CLOSE(q(state::TX, state::TX), th * th * (1. + tx * tx) * n2, 1e-12);
  BOOST_CHECK_CLOSE(q(state::TY, state::TY), th * th * (1. + ty * ty) * n2, 1e-12);
  BOOST_CHECK_CLOSE(q(state::TX, state::TY), th * th * tx * ty * n2, 1e-12);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      if ((i == state::TX || i == state::TY) && (j == state::TX || j == state::TY)) {
        continue;
      }
      BOOST_CHECK_EQUAL(q(i, j), 0.);
    }
  }
}

// Highland: 1 GeV/c muon through 1% of a radiation length, a single slab (T = its own L/X0).
BOOST_AUTO_TEST_CASE(highland) {
  double const x0 = 193.2;
  BOOST_CHECK_CLOSE(highland_theta0(1000., mu, 0.01 * x0, x0, 0.01), 1.12e-3, 1.);
}

// Highland with the logarithm on the traversed radiation lengths (issue 185): for constant momentum the squares of the
// angles of the layers add up to the square of the angle of the whole material, whatever the layers (materials,
// thicknesses, slopes) and the particle. Only rounding separates the two sides: 1e-12 relative.
BOOST_AUTO_TEST_CASE(highland_on_the_traversed_radiation_lengths) {
  using sand::tracker::kalman::test::proton;
  // Graphite, a drift gas and Mylar: X0 193.2, 33000 and 287 mm, different thicknesses
  std::vector<sand::material_layer> layers;
  for (int i = 0; i < 20; ++i) {
    layers.push_back(graphite(10. * i, 0.5 + 0.2 * i));
    layers.push_back({10. * i + 2., 6., {"gas", 1.8e-3, 33000., 0.5, 90e-6, {}}});
    layers.push_back({10. * i + 4., 0.02, {"Mylar", 1.4, 287., 0.52, 78.7e-6, {}}});
  }
  double const tx = 0.3, ty = -0.2;
  double big_t = 0.;
  for (auto const& l : layers) {
    big_t += layer_path_length(l, tx, ty) / l.material.radiation_length;
  }
  for (auto const& particle : {mu, proton, alpha}) {
    for (double p : {150., 1000., 8000.}) {
      double sum2 = 0.;
      for (auto const& l : layers) {
        double const th =
            highland_theta0(p, particle, layer_path_length(l, tx, ty), l.material.radiation_length, big_t);
        sum2 += th * th;
      }
      // The whole thickness as one layer, of any radiation length
      double const whole = highland_theta0(p, particle, big_t * 100., 100., big_t);
      BOOST_CHECK_CLOSE(sum2, whole * whole, 1e-10); // percent: relative 1e-12
    }
  }
  // T' = max(T, L/X0): any T up to the thickness of the layer gives the angle of the layer alone (T = L/X0, a single
  // slab), bit for bit
  sand::material_layer const l = layers.front();
  double const len = layer_path_length(l, tx, ty), x0 = l.material.radiation_length;
  double const alone = highland_theta0(1000., mu, len, x0, len / x0);
  BOOST_CHECK_EQUAL(highland_theta0(1000., mu, len, x0, 0.), alone);
  BOOST_CHECK_EQUAL(highland_theta0(1000., mu, len, x0, 0.5 * len / x0), alone);
  // and a thicker track gives a larger angle to the same layer
  BOOST_CHECK_GT(highland_theta0(1000., mu, len, x0, big_t), alone);
}

// The traversed radiation lengths are checked where they are used: negative, NaN or infinite values are rejected by the
// material steps and, before any computation, by propagate() with material, also when no layer is crossed. Zero is
// valid: the formula per layer.
BOOST_AUTO_TEST_CASE(traversed_radiation_lengths_checks) {
  double const qnan            = std::numeric_limits<double>::quiet_NaN();
  double const inf             = std::numeric_limits<double>::infinity();
  sand::material_layer const l = graphite(500.);
  state::vector_t par;
  par[state::QOP] = 1. / 1000.;
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  sand::material_map const mb({l});
  auto const in = make_state(0., 0., 0.1, 0.1, 1. / 1000., 0.);
  for (double bad : {-1e-3, -inf, qnan, inf}) {
    BOOST_CHECK_THROW(material_step(par, l, mu, +1, bad), std::invalid_argument);
    BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, energy_loss_model(mu, l, 4.), bad), std::invalid_argument);
    BOOST_CHECK_THROW(propagate(in, 1000., mu, bf, mb, bad, prop), std::invalid_argument);
    BOOST_CHECK_THROW(propagate(in, 100., mu, bf, mb, bad, prop), std::invalid_argument); // no layer
    BOOST_CHECK_THROW(check_traversed_radiation_lengths(bad, "test"), std::invalid_argument);
  }
  BOOST_CHECK(material_step(par, l, mu, +1, 0.));
  BOOST_CHECK(propagate(in, 1000., mu, bf, mb, 0., prop));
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
  sand::particle const alpha_q1 = test::with_unit_charge(alpha); // same mass, unit charge

  // Highland written out, with z = 2 and z = 1
  double const th2 = 13.6 / (beta * p) * 2. * std::sqrt(t) * (1. + 0.038 * std::log(t * 4. / (beta * beta)));
  double const th1 = 13.6 / (beta * p) * 1. * std::sqrt(t) * (1. + 0.038 * std::log(t / (beta * beta)));
  BOOST_CHECK_CLOSE(highland_theta0(p, alpha, t * x0, x0, t), th2, 1e-10);
  BOOST_CHECK_CLOSE(highland_theta0(p, alpha_q1, t * x0, x0, t), th1, 1e-10);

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
  state::vector_t par;
  par[state::TX]  = 0.1;
  par[state::TY]  = -0.2;
  par[state::QOP] = -2. / p;
  auto const res = material_step(par, l, alpha, +1, t_tracker);
  BOOST_REQUIRE(res);
  double const len = layer_path_length(l, par[state::TX], par[state::TY]);
  BOOST_CHECK_CLOSE(res->energy_change, -len * bethe_bloch(p, alpha, l), 0.1);
  double const e1 = e + res->energy_change, p1 = std::sqrt(e1 * e1 - m * m);
  BOOST_CHECK_CLOSE(res->par[state::QOP], -2. / p1, 1e-10);
  double const em = e + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
  auto const q = scattering_noise(highland_theta0(pm, alpha, len, l.material.radiation_length, t_tracker),
                                  par[state::TX], par[state::TY]);
  BOOST_CHECK_CLOSE(res->noise(state::TX, state::TX), q(state::TX, state::TX), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(state::TY, state::TY), q(state::TY, state::TY), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(state::TX, state::TY), q(state::TX, state::TY), 1e-10);
  // A unit charge with the same q/p has half the momentum, and loses more energy (lower beta)
  auto const unit = material_step(par, l, alpha_q1, +1, t_tracker);
  BOOST_REQUIRE(unit);
  BOOST_CHECK_CLOSE(unit->energy_change, -len * bethe_bloch(p / 2., alpha_q1, l), 0.1);
}

namespace {
  /// Whether f throws std::invalid_argument with a message that points to issue 174 (the electron model)
  template <typename F>
  bool rejected_until_issue_174(F&& f) {
    try {
      f();
    } catch (const std::invalid_argument& e) {
      return std::string(e.what()).find("issue 174") != std::string::npos;
    }
    return false;
  }
} // namespace

// Electrons and positrons are outside the energy-loss model: they are
// rejected where the model is chosen, in the material steps, and at the entry of propagate() with material, whether
// layers are crossed or not. The muon is accepted. Without material the hypothesis only enters the time of flight, and
// the electron is accepted.
BOOST_AUTO_TEST_CASE(electrons_rejected) {
  using sand::tracker::kalman::test::electron;
  using sand::tracker::kalman::test::proton;
  sand::particle const positron{-11, "e+", electron.mass, 1., "Lepton"};

  sand::material_layer const l = graphite(0.);
  double const len             = l.thickness;
  state::vector_t par;
  par[state::QOP] = -1. / 500.;

  for (auto const& particle : {electron, positron}) {
    BOOST_CHECK(rejected_until_issue_174([&] { energy_loss_model(particle, l, len); }));
    BOOST_CHECK(rejected_until_issue_174([&] { reject_electron(particle, "test"); }));
    BOOST_CHECK(rejected_until_issue_174([&] { material_step(par, l, particle, +1, t_tracker); }));
    BOOST_CHECK(rejected_until_issue_174([&] { material_step_mixture(par, l, particle, +1, {{1.}}, t_tracker); }));
  }
  for (auto const& particle : {mu, proton, alpha}) {
    BOOST_CHECK_NO_THROW(reject_electron(particle, "test"));
    BOOST_CHECK_EQUAL(energy_loss_model(particle, l, len).size(), 1u);
    BOOST_CHECK(material_step(par, l, particle, +1, t_tracker));
  }

  // propagate() with material: rejected before any computation, also when no layer is crossed
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  auto const in = make_state(0., 0., 0.1, 0., -1. / 500., 0.);
  sand::material_map const layers(ten_layers());
  sand::material_map const empty({});
  for (auto* mb : {&layers, &empty}) {
    BOOST_CHECK(rejected_until_issue_174([&] { propagate(in, 1100., electron, bf, *mb, t_tracker, prop); }));
    BOOST_CHECK(propagate(in, 1100., mu, bf, *mb, t_tracker, prop));
  }
  BOOST_CHECK(propagate(in, 1100., electron, bf, prop));

  // A session propagates as propagate(): it rejects the electron, with or without layers
  sand::tracker::wire_calibration const cal{0.04, 180., 2.5, 12.};
  session with(bf, layers, prop, cal, test::standard_daf());
  BOOST_CHECK(rejected_until_issue_174([&] { with.propagate(in, 1100., electron); }));
  session without(bf, test::no_material, prop, cal, test::standard_daf());
  BOOST_CHECK(rejected_until_issue_174([&] { without.propagate(in, 1100., electron); }));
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
    sand::particle particle;
    double p;
  };
  for (auto const& c :
       {particle_case{"mu", mu, 200.}, particle_case{"mu", mu, 1000.}, particle_case{"mu", mu, 3000.},
        particle_case{"p", proton, 150.}, particle_case{"p", proton, 450.}, particle_case{"p", proton, 1100.}}) {
    double const m = c.particle.mass, e = std::sqrt(c.p * c.p + m * m);
    double const b2 = c.p * c.p / (e * e), bg2 = c.p * c.p / (m * m), g = e / m, r = me / m;
    double const tmax = 2. * me * bg2 / (1. + 2. * g * r + r * r);
    double const xi   = 0.5 * k * z_over_a * rho * (len / 10.) / b2; // length in cm
    double const bohr = xi * tmax * (1. - 0.5 * b2);
    BOOST_TEST_MESSAGE(c.name << " p " << c.p << ": kappa " << xi / tmax << ", sigma Bohr " << std::sqrt(bohr)
                              << " MeV");
    BOOST_CHECK_CLOSE(max_energy_transfer(c.p, c.particle), tmax, 1e-3); // percent
    BOOST_CHECK_CLOSE(landau_xi(c.p, c.particle, l, len), xi, 1e-3);
    BOOST_CHECK_CLOSE(bohr_energy_variance(c.p, c.particle, l, len), bohr, 1e-3);
  }
  // xi has the factor q^2: an alpha has four times the xi of a unit charge with the same mass and momentum
  sand::particle const alpha_q1 = test::with_unit_charge(alpha);
  BOOST_CHECK_CLOSE(landau_xi(8000., alpha, l, len), 4. * landau_xi(8000., alpha_q1, l, len), 1e-12);
  BOOST_CHECK_EQUAL(landau_xi(1000., mu, l, 0.), 0.);
}

// The noise of the material step: the scattering noise on the slopes, unchanged, and on q/p (d(q/p)/dE)^2 var(E) with
// both factors at the midpoint energy; nothing else.
BOOST_AUTO_TEST_CASE(material_step_qop_noise) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& particle : {mu, proton}) {
    for (double qop : {-1. / 1000., 1. / 300.}) {
      state::vector_t par;
      par[state::TX]  = 0.2;
      par[state::TY]  = -0.3;
      par[state::QOP] = qop;
      auto const res = material_step(par, l, particle, +1, t_tracker);
      BOOST_REQUIRE(res);
      double const m = particle.mass, p0 = 1. / std::abs(qop), e0 = std::sqrt(p0 * p0 + m * m);
      double const em = e0 + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
      double const len = layer_path_length(l, par[state::TX], par[state::TY]);
      double const q   = qop > 0 ? 1. : -1.;
      double const var = bohr_energy_variance(pm, particle, l, len);
      BOOST_CHECK_GT(var, 0.);
      // em is the midpoint of the library to the last bits (E0 + E1)/2 against E0 + (E1 - E0)/2: 1e-10 relative
      BOOST_CHECK_CLOSE(res->energy_variance, var, 1e-8);
      double const dq_de = -q * em / (pm * pm * pm);
      BOOST_CHECK_CLOSE(res->noise(state::QOP, state::QOP), dq_de * dq_de * var, 1e-8);
      auto const scat = scattering_noise(highland_theta0(pm, particle, len, l.material.radiation_length, t_tracker),
                                         par[state::TX], par[state::TY]);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        for (unsigned int j = 0; j < state::s_dim; ++j) {
          if (i == state::QOP && j == state::QOP) {
            continue;
          }
          BOOST_CHECK_EQUAL(res->noise(i, j), scat(i, j));
        }
      }
    }
  }
  // A straight track (q/p = 0) still gets no noise
  state::vector_t straight;
  auto const none = material_step(straight, l, mu, +1, t_tracker);
  BOOST_REQUIRE(none);
  BOOST_CHECK_EQUAL(none->noise(state::QOP, state::QOP), 0.);
  BOOST_CHECK_EQUAL(none->energy_variance, 0.);
}

// Through a layer, var(q/p) is the propagation of the input covariance with the Jacobian plus the new term: the field
// does not change q/p, so after the layer the term is added unchanged to F C F^T.
BOOST_AUTO_TEST_CASE(qop_variance_after_a_layer) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  sand::material_map const mb({graphite(500.)});
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    in.cov(i, i) = 1e-2 * (i + 1);
  }
  in.cov(state::QOP, state::QOP) = 1e-10;
  in.cov(state::TX, state::QOP)  = 1e-8;
  auto const res   = propagate(in, 1000., mu, bf, mb, t_tracker, prop);
  BOOST_REQUIRE(res);
  // the material step as the propagator does it, to get its noise
  auto const seg = propagate(in, 500., mu, bf, prop);
  BOOST_REQUIRE(seg);
  auto const mat = material_step(seg->out.par, graphite(500.), mu, +1, t_tracker);
  BOOST_REQUIRE(mat);
  BOOST_CHECK_GT(mat->noise(state::QOP, state::QOP), 0.);
  state::sym_matrix_t const transported = ROOT::Math::Similarity(res->F, in.cov);
  // q/p is constant in the field, so the noise reaches the end plane unchanged; the difference of two numbers of order
  // 1e-10 computed in different orders, with the noise about 1e-14: tolerance 1e-6 relative on the noise
  BOOST_CHECK_CLOSE(res->out.cov(state::QOP, state::QOP) - transported(state::QOP, state::QOP),
                    mat->noise(state::QOP, state::QOP), 1e-4);
}

// Forward and then backward through the same layers: the covariance grows by the same q/p and scattering noise in both
// directions (the noise is added, not subtracted, when the particle gains energy), for a particle moving along +z and
// -z.
BOOST_AUTO_TEST_CASE(qop_noise_both_directions) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& particle : {mu, proton}) {
    state::vector_t par;
    par[state::TX]  = 0.1;
    par[state::TY]  = 0.2;
    par[state::QOP] = 1. / 400.;
    auto const fw = material_step(par, l, particle, +1, t_tracker);
    BOOST_REQUIRE(fw);
    auto const bw = material_step(fw->par, l, particle, -1, t_tracker);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->noise(state::QOP, state::QOP), 0.);
    BOOST_CHECK_GT(bw->noise(state::QOP, state::QOP), 0.);
    // Same midpoint up to the convergence of the iteration (1e-14 of E): 1e-10 relative
    BOOST_CHECK_CLOSE(bw->noise(state::QOP, state::QOP), fw->noise(state::QOP, state::QOP), 1e-8);
    BOOST_CHECK_CLOSE(bw->energy_variance, fw->energy_variance, 1e-8);
    // The scattering noise too: same midpoint and same traversed radiation lengths in both directions
    BOOST_CHECK_GT(fw->noise(state::TX, state::TX), 0.);
    BOOST_CHECK_CLOSE(bw->noise(state::TX, state::TX), fw->noise(state::TX, state::TX), 1e-8);
    BOOST_CHECK_CLOSE(bw->noise(state::TY, state::TY), fw->noise(state::TY, state::TY), 1e-8);
    BOOST_CHECK_CLOSE(bw->noise(state::TX, state::TY), fw->noise(state::TX, state::TY), 1e-8);
  }
  // Same through the propagator, one layer, for both directions of motion. With zero input covariance, var(q/p) on
  // the end plane is the noise of the layer (the field does not change q/p): the forward pass, along the motion, and
  // the backward pass from its result, against the motion, give the same positive value.
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    sand::material_map const mb({graphite(0.5 * z1)});
    auto const in = make_state(0., 0., 0.1, -0.05, 1. / 400., 0., dir);
    auto const fw = propagate(in, z1, proton, bf, mb, t_tracker, prop);
    BOOST_REQUIRE(fw);
    auto back_in  = fw->out;
    back_in.cov   = state::sym_matrix_t();
    auto const bw = propagate(back_in, 0., proton, bf, mb, t_tracker, prop);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->out.cov(state::QOP, state::QOP), 0.);
    BOOST_CHECK_GT(bw->out.cov(state::QOP, state::QOP), 0.);
    BOOST_CHECK_CLOSE(bw->out.cov(state::QOP, state::QOP), fw->out.cov(state::QOP, state::QOP), 1e-8);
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
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  propagator_config const pc{20., 1e3};
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    sand::material_map const mb({graphite(0.), graphite(0.5 * z1), graphite(z1)});
    auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0., dir);
    auto const fw = propagate(in, z1, mu, bf, mb, t_tracker, pc);
    BOOST_REQUIRE(fw);
    auto const bw = propagate(fw->out, 0., mu, bf, mb, t_tracker, pc);
    BOOST_REQUIRE(bw);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      if (i == state::QOP) {
        BOOST_CHECK_CLOSE(bw->out.par[i], in.par[i], 1e-4); // percent: relative 1e-6
      } else {
        BOOST_CHECK_SMALL(bw->out.par[i] - in.par[i], 1e-7);
      }
    }
    // The layer on the starting plane of the forward pass is not crossed: same result without it
    sand::material_map const without_first({graphite(0.5 * z1), graphite(z1)});
    auto const no_first = propagate(in, z1, mu, bf, without_first, t_tracker, pc);
    BOOST_REQUIRE(no_first);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(no_first->out.par[i], fw->out.par[i]);
    }
  }
}

// Forward through several layers and back gives the initial q/p; a backward-moving particle propagated towards
// smaller z loses energy.
BOOST_AUTO_TEST_CASE(energy_loss_direction) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  sand::material_map const mb(ten_layers());
  auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0.);
  auto const fw = propagate(in, 1100., mu, bf, mb, t_tracker, prop);
  BOOST_REQUIRE(fw);
  BOOST_CHECK_GT(std::abs(fw->out.par[state::QOP]), std::abs(in.par[state::QOP])); // lost momentum
  BOOST_CHECK_LT(fw->out.par[state::QOP], 0.);                                     // kept the charge sign
  auto const bw = propagate(fw->out, 0., mu, bf, mb, t_tracker, prop);
  BOOST_REQUIRE(bw);
  BOOST_CHECK_CLOSE(bw->out.par[state::QOP], in.par[state::QOP], 1e-4); // percent: relative 1e-6

  sand::material_map const mb_neg(ten_layers(-1.));
  auto const back_in = make_state(0., 0., 0.1, 0.1, 1. / 500., 0., -1);
  auto const back    = propagate(back_in, -1100., mu, bf, mb_neg, t_tracker, prop);
  BOOST_REQUIRE(back);
  BOOST_CHECK_GT(std::abs(back->out.par[state::QOP]), std::abs(back_in.par[state::QOP]));
  BOOST_CHECK_GT(back->out.par[state::QOP], 0.);
  // Same particle, propagated against its motion towards larger z: it gains energy.
  sand::material_map const forward_layers(ten_layers());
  auto const against = propagate(back_in, 1100., mu, bf, forward_layers, t_tracker, prop);
  BOOST_REQUIRE(against);
  BOOST_CHECK_LT(std::abs(against->out.par[state::QOP]), std::abs(back_in.par[state::QOP]));
}

// A slow muon stops in a thick layer: no result.
BOOST_AUTO_TEST_CASE(stopping_particle) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  sand::material_map const mb({graphite(50., 100.)});
  BOOST_CHECK(!propagate(make_state(0., 0., 0., 0., 1. / 50., 0.), 200., mu, bf, mb, t_tracker, prop));
  BOOST_CHECK(propagate(make_state(0., 0., 0., 0., 1. / 500., 0.), 200., mu, bf, mb, t_tracker, prop));
}

// With no layers crossed the result is the field-only one, bit for bit.
BOOST_AUTO_TEST_CASE(no_layer_crossed) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    in.cov(i, i) = 0.1 * (i + 1);
  }
  in.cov(state::X, state::TX) = 0.01;
  sand::material_map const empty({});
  sand::material_map const outside({graphite(-50.), graphite(0.), graphite(2000.)});
  auto const ref = propagate(in, 1500., mu, bf, prop);
  BOOST_REQUIRE(ref);
  for (auto* mb : {&empty, &outside}) {
    auto const res = propagate(in, 1500., mu, bf, *mb, t_tracker, prop);
    BOOST_REQUIRE(res);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(res->out.par[i], ref->out.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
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
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  propagator_config const pc{10., 1e3};
  struct particle_case {
    const char* name;
    sand::particle particle;
    double qop;
  };
  for (auto const& pcase : {particle_case{"mu", mu, -1. / 400.}, particle_case{"alpha", alpha, -2. / 8000.}}) {
    for (int dir : {+1, -1}) {
      for (int along : {+1, -1}) {
        double const z = dir * along * 1200.;
        sand::material_map const mb(ten_layers(dir * along));
        auto const in  = make_state(10., -20., 0.3, -0.2, pcase.qop, 5., dir);
        auto const ref = propagate(in, z, pcase.particle, bf, mb, t_tracker, pc);
        BOOST_REQUIRE(ref);
        double const eps[state::s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
        for (unsigned int j = 0; j < state::s_dim; ++j) {
          auto up = in, dn = in;
          up.par[j] += eps[j];
          dn.par[j] -= eps[j];
          auto const ru = propagate(up, z, pcase.particle, bf, mb, t_tracker, pc);
          auto const rd = propagate(dn, z, pcase.particle, bf, mb, t_tracker, pc);
          BOOST_REQUIRE(ru && rd);
          for (unsigned int i = 0; i < state::s_dim; ++i) {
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
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  auto const layers = ten_layers();
  sand::material_map const mb(layers);
  double const z_end = 1100.;
  struct particle_case {
    const char* name;
    sand::particle particle;
    double qop;
  };
  for (auto const& pc : {particle_case{"mu", mu, -1. / 1000.}, particle_case{"p", proton, 1. / 600.}}) {
    auto const in = make_state(0., 0., 0.1, -0.05, pc.qop, 0.);
    // The toy and the propagation scatter with the same traversed radiation lengths, those of the ten layers along the
    // straight line of the start (those of this propagation, as session::propagate() takes them)
    double const track = mb.radiation_lengths(in.position(), in.direction(), z_end);
    auto const mean    = propagate(in, z_end, pc.particle, bf, mb, track, prop);
    BOOST_REQUIRE(mean);

    std::mt19937 rng(4242), rng_energy(4343);
    std::normal_distribution<double> g(0., 1.), g_energy(0., 1.); // separate objects: each caches a deviate
    int const n                = 2000;
    unsigned int const idx[5]  = {state::X, state::Y, state::TX, state::TY, state::QOP};
    char const* const names[5] = {"x", "y", "tx", "ty", "q/p"};
    double sum[5] = {0, 0, 0, 0, 0}, sum2[5] = {0, 0, 0, 0, 0};
    double const m = pc.particle.mass, q = pc.qop > 0 ? 1. : -1.;
    for (int k = 0; k < n; ++k) {
      state truth = in;
      for (auto const& l : layers) {
        auto const r = propagate(truth, l.z, pc.particle, bf, prop);
        BOOST_REQUIRE(r);
        auto const ms = material_step(r->out.par, l, pc.particle, +1, track);
        BOOST_REQUIRE(ms);
        truth     = r->out;
        truth.par = ms->par;
        // Correlated Gaussian kick on (tx, ty) with covariance Q, by Cholesky decomposition
        double const a = ms->noise(state::TX, state::TX), b = ms->noise(state::TX, state::TY),
                     c   = ms->noise(state::TY, state::TY);
        double const l11 = std::sqrt(a), l21 = b / l11, l22 = std::sqrt(c - l21 * l21);
        double const g1 = g(rng), g2 = g(rng);
        truth.par[state::TX] += l11 * g1;
        truth.par[state::TY] += l21 * g1 + l22 * g2;
        // Fluctuation of the energy after the layer
        double const p1       = 1. / std::abs(truth.par[state::QOP]);
        double const e1 = std::sqrt(p1 * p1 + m * m) + std::sqrt(ms->energy_variance) * g_energy(rng_energy);
        truth.par[state::QOP] = q / std::sqrt(e1 * e1 - m * m);
      }
      auto const end = propagate(truth, z_end, pc.particle, bf, prop);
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

// session.propagate with a material must be the free propagate with the same material and field, the settings
// of the session and the radiation lengths of this propagation: the material along the straight line of the input
// state from its plane to the target (issue 185). It replaces engine.propagate with material of the old API: the
// engine no longer propagates. The same holds for a session that holds the material.
BOOST_AUTO_TEST_CASE(session_propagate_with_material) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0.05, -0.02));
  propagator_config const pc{20., 1e3};
  sand::tracker::wire_calibration const cal{0.04, 180., 2.5, 12.};
  session kf(field, test::no_material, pc, cal, test::standard_daf());
  sand::material_map const mb(ten_layers());
  session own(field, mb, pc, cal, test::standard_daf());
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    in.cov(i, i) = 1e-2 * (i + 1);
  }
  auto const segment = [&](double z_to) { return mb.radiation_lengths(in.position(), in.direction(), z_to); };
  // The ten layers, the first six, and none (upstream of the start)
  for (double z : {1100., 550., -300.}) {
    double const t = segment(z);
    BOOST_TEST_MESSAGE("radiation lengths of the propagation to z = " << z << ": " << t << " X0");
    check_identical(kf.propagate(in, z, mu, mb), propagate(in, z, mu, field, mb, t, pc));
    check_identical(own.propagate(in, z, mu), propagate(in, z, mu, field, mb, t, pc));
  }
  // The radiation lengths are those of the segment: a propagation through half of the layers scatters with those of
  // that half, not with those of the whole track, so its slope noise is smaller than with those of all ten
  BOOST_CHECK_LT(segment(550.), segment(1100.));
  auto const half       = own.propagate(in, 550., mu);
  auto const half_whole = propagate(in, 550., mu, field, mb, segment(1100.), pc);
  BOOST_REQUIRE(half && half_whole);
  BOOST_CHECK_LT(half->out.cov(state::TY, state::TY), half_whole->out.cov(state::TY, state::TY));
  BOOST_CHECK_EQUAL(half->out.par[state::QOP], half_whole->out.par[state::QOP]); // the energy loss does not depend on T
  // The material is used: through the ten layers the momentum and the covariance differ from the field-only result.
  auto const with    = kf.propagate(in, 1100., mu, mb);
  auto const without = kf.propagate(in, 1100., mu);
  BOOST_REQUIRE(with && without);
  BOOST_CHECK_GT(std::abs(with->out.par[state::QOP]), std::abs(without->out.par[state::QOP]));
  BOOST_CHECK_GT(with->out.cov(state::TX, state::TX), without->out.cov(state::TX, state::TX));
  // and the step of the session: with another step the result differs (Runge-Kutta truncation).
  auto const coarse = propagate(in, 1100., mu, field, mb, segment(1100.), {200., 1e3});
  BOOST_REQUIRE(coarse);
  BOOST_CHECK_NE(coarse->out.par[state::Y], with->out.par[state::Y]);
  // An unbound session throws, with material too
  session unbound;
  BOOST_CHECK_THROW(unbound.propagate(in, 1100., mu, mb), std::logic_error);
}

BOOST_AUTO_TEST_SUITE_END()

namespace {
  double const s_eps = std::numeric_limits<double>::epsilon();

  /// The two material effects are identical, bit for bit
  void check_identical(const material_effects& a, const material_effects& b) {
    BOOST_CHECK_EQUAL(a.energy_change, b.energy_change);
    BOOST_CHECK_EQUAL(a.energy_variance, b.energy_variance);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(a.par[i], b.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(a.F(i, j), b.F(i, j));
        BOOST_CHECK_EQUAL(a.noise(i, j), b.noise(i, j));
      }
    }
  }

  /// |a - b| within n roundings of the larger of |a|, |b| and scale: for values computed with the same formula in
  /// another order of the operations, n of the order of the number of operations.
  bool within_roundings(double a, double b, double n, double scale = 0.) {
    return std::abs(a - b) <= n * s_eps * std::max({std::abs(a), std::abs(b), scale});
  }

  /// Effects with every element set, all different: q/p = qop, the other parameters the same for all calls, F and
  /// the noise scaled by k
  material_effects synthetic_effects(double qop, double k) {
    material_effects e;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      e.par[i] = 0.1 * (i + 1);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        e.F(i, j) = k * (i == j ? 1. : 0.01 * (i + 2 * j + 1));
        if (j <= i) {
          e.noise(i, j) = k * 1e-6 * (1 + i + j);
        }
      }
    }
    e.par[state::QOP] = qop;
    e.energy_change   = -1000. * k;
    e.energy_variance = 0.3 * k;
    return e;
  }

  /// Energy of the particle from q/p
  double energy_of(double qop, const sand::particle& particle) {
    double const p = std::abs(particle.charge) / std::abs(qop);
    return std::sqrt(p * p + particle.mass * particle.mass);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(material_mixture)

// The model of every particle supported today has one component of weight 1, the ionisation; material_step() returns
// that component unchanged, bit for bit, in both directions, and nothing for both when the particle stops.
BOOST_AUTO_TEST_CASE(one_component_is_the_identity) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& particle : {mu, proton, alpha}) {
    auto const model = energy_loss_model(particle, l, 4.5);
    BOOST_REQUIRE_EQUAL(model.size(), 1u);
    BOOST_CHECK_EQUAL(model[0].weight, 1.);
    BOOST_CHECK_EQUAL(model[0].kept_fraction, 1.);
    BOOST_CHECK_EQUAL(model[0].kept_fraction_variance, 0.);
    for (int sign : {+1, -1}) {
      state::vector_t par;
      par[state::TX] = 0.3;
      par[state::TY] = -0.2;
      par[state::QOP] =
          -std::abs(particle.charge) / (std::abs(particle.charge) > 1. ? 8000. : 600.); // the alpha of 300 MeV/c stops
      double const len = layer_path_length(l, par[state::TX], par[state::TY]);
      auto const mix   = material_step_mixture(par, l, particle, sign, energy_loss_model(particle, l, len), t_tracker);
      BOOST_REQUIRE_EQUAL(mix.size(), 1u);
      BOOST_CHECK_EQUAL(mix[0].weight, 1.);
      BOOST_REQUIRE(mix[0].effects);
      auto const red = reduce_material_mixture(mix);
      auto const one = material_step(par, l, particle, sign, t_tracker);
      BOOST_REQUIRE(red && one);
      check_identical(*red, *mix[0].effects);
      check_identical(*one, *mix[0].effects);
    }
  }
  // A proton of 20 MeV/c stops in 4 mm of graphite: no effects for the component, nothing after the reduction
  state::vector_t slow;
  slow[state::QOP] = 1. / 20.;
  auto const mix = material_step_mixture(slow, l, proton, +1, energy_loss_model(proton, l, 4.), t_tracker);
  BOOST_REQUIRE_EQUAL(mix.size(), 1u);
  BOOST_CHECK(!mix[0].effects);
  BOOST_CHECK(!reduce_material_mixture(mix));
  BOOST_CHECK(!material_step(slow, l, proton, +1, t_tracker));
}

// Reduction of two and three synthetic components against the moment formulas written out here. The formulas sum at
// most three terms in an order that can differ from the library's: a few roundings.
BOOST_AUTO_TEST_CASE(reduction_moments) {
  material_effects const a = synthetic_effects(-1. / 500., 1.);
  material_effects const b = synthetic_effects(-1. / 450., 1.5);
  material_effects const c = synthetic_effects(-1. / 700., 0.5);

  // Two components, weights 0.3 and 0.7
  {
    double const wa = 0.3, wb = 0.7;
    auto const r = reduce_material_mixture({{wa, a}, {wb, b}});
    BOOST_REQUIRE(r);
    double const qop = wa * a.par[state::QOP] + wb * b.par[state::QOP];
    double const de  = wa * a.energy_change + wb * b.energy_change;
    BOOST_CHECK(within_roundings(r->par[state::QOP], qop, 4.));
    BOOST_CHECK(within_roundings(r->energy_change, de, 4.));
    BOOST_CHECK(within_roundings(r->energy_variance,
                                 wa * a.energy_variance + wb * b.energy_variance
                                     + wa * (a.energy_change - de) * (a.energy_change - de)
                                     + wb * (b.energy_change - de) * (b.energy_change - de),
                                 8.));
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      if (i != state::QOP) {
        BOOST_CHECK_EQUAL(r->par[i], a.par[i]);
      }
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK(within_roundings(r->F(i, j), wa * a.F(i, j) + wb * b.F(i, j), 4.));
        double noise = wa * a.noise(i, j) + wb * b.noise(i, j);
        if (i == state::QOP && j == state::QOP) {
          noise += wa * (a.par[state::QOP] - qop) * (a.par[state::QOP] - qop)
                 + wb * (b.par[state::QOP] - qop) * (b.par[state::QOP] - qop);
        }
        BOOST_CHECK(within_roundings(r->noise(i, j), noise, 8.));
      }
    }
    // The spread of the means adds to the variance of q/p: it is larger than the mean of the variances
    BOOST_CHECK_GT(r->noise(state::QOP, state::QOP),
                   wa * a.noise(state::QOP, state::QOP) + wb * b.noise(state::QOP, state::QOP));
  }

  // Three components, weights 0.5, 0.3, 0.2
  double const w[3]                   = {0.5, 0.3, 0.2};
  material_effects const* const e3[3] = {&a, &b, &c};
  auto const r3                       = reduce_material_mixture({{w[0], a}, {w[1], b}, {w[2], c}});
  BOOST_REQUIRE(r3);
  double qop = 0., de = 0., var_qop = 0., var_e = 0.;
  for (int k = 0; k < 3; ++k) {
    qop += w[k] * e3[k]->par[state::QOP];
    de += w[k] * e3[k]->energy_change;
  }
  for (int k = 0; k < 3; ++k) {
    var_qop +=
        w[k] * (e3[k]->noise(state::QOP, state::QOP) + (e3[k]->par[state::QOP] - qop) * (e3[k]->par[state::QOP] - qop));
    var_e += w[k] * (e3[k]->energy_variance + (e3[k]->energy_change - de) * (e3[k]->energy_change - de));
  }
  BOOST_CHECK(within_roundings(r3->par[state::QOP], qop, 6.));
  BOOST_CHECK(within_roundings(r3->energy_change, de, 6.));
  BOOST_CHECK(within_roundings(r3->noise(state::QOP, state::QOP), var_qop, 12.));
  BOOST_CHECK(within_roundings(r3->energy_variance, var_e, 12.));
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      BOOST_CHECK(within_roundings(r3->F(i, j), w[0] * a.F(i, j) + w[1] * b.F(i, j) + w[2] * c.F(i, j), 6.));
      if (!(i == state::QOP && j == state::QOP)) {
        BOOST_CHECK(
            within_roundings(r3->noise(i, j), w[0] * a.noise(i, j) + w[1] * b.noise(i, j) + w[2] * c.noise(i, j), 6.));
      }
    }
  }
}

// Components that stop are dropped and the weights of the others renormalised; if one is left it is returned
// unchanged; if all stop there is no result.
BOOST_AUTO_TEST_CASE(reduction_drops_stopped_components) {
  material_effects const a = synthetic_effects(-1. / 500., 1.);
  material_effects const b = synthetic_effects(-1. / 450., 1.5);
  // weights 0.2 (stopped), 0.2, 0.6: the two left have weights 0.25 and 0.75, as the mixture {0.25 a, 0.75 b}
  auto const dropped = reduce_material_mixture({{0.2, std::nullopt}, {0.2, a}, {0.6, b}});
  auto const direct  = reduce_material_mixture({{0.25, a}, {0.75, b}});
  BOOST_REQUIRE(dropped && direct);
  BOOST_CHECK(within_roundings(dropped->par[state::QOP], direct->par[state::QOP], 4.));
  BOOST_CHECK(within_roundings(dropped->energy_change, direct->energy_change, 4.));
  BOOST_CHECK(within_roundings(dropped->energy_variance, direct->energy_variance, 8.));
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      BOOST_CHECK(within_roundings(dropped->F(i, j), direct->F(i, j), 4.));
      BOOST_CHECK(within_roundings(dropped->noise(i, j), direct->noise(i, j), 8.));
    }
  }
  // One left: returned as it is, whatever its weight
  auto const one = reduce_material_mixture({{0.7, std::nullopt}, {0.3, b}});
  BOOST_REQUIRE(one);
  check_identical(*one, b);
  // All stopped
  BOOST_CHECK(!reduce_material_mixture({{0.4, std::nullopt}, {0.6, std::nullopt}}));
  BOOST_CHECK(!reduce_material_mixture({{1., std::nullopt}}));
}

// The reduction rejects what is not a mixture of effects of the same layer on the same state.
BOOST_AUTO_TEST_CASE(reduction_checks_input) {
  material_effects const a = synthetic_effects(-1. / 500., 1.);
  material_effects b       = synthetic_effects(-1. / 450., 1.5);
  double const qnan        = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_THROW(reduce_material_mixture({}), std::invalid_argument);
  BOOST_CHECK_THROW(reduce_material_mixture({{0., a}, {1., b}}), std::invalid_argument);
  BOOST_CHECK_THROW(reduce_material_mixture({{-0.5, a}, {1.5, b}}), std::invalid_argument);
  BOOST_CHECK_THROW(reduce_material_mixture({{qnan, a}, {1., b}}), std::invalid_argument);
  BOOST_CHECK_THROW(reduce_material_mixture({{0.5, std::nullopt}, {0., std::nullopt}}), std::invalid_argument);
  b.par[state::TX] += 1e-3;
  BOOST_CHECK_THROW(reduce_material_mixture({{0.5, a}, {0.5, b}}), std::invalid_argument);
}

// Two components with different kept fractions through a layer, both directions, as the components of a
// Bethe-Heitler mixture (issue 174): the same ionisation, then E1 = z Ec. Each component: its q/p, Jacobian and q/p
// noise are those of the same component alone, bit for bit (the energy loss of a component does not depend on the
// others); its energy is z times that of the ionisation alone along the motion, and the inverse against it. The
// scattering noise is the same for both, at the weighted mean midpoint energy. The reduced effects follow the moment
// formulas.
BOOST_AUTO_TEST_CASE(two_components_through_a_layer) {
  sand::material_layer const l = graphite(0., 4.);
  energy_loss_mixture const model{{0.25, 0.95, 1e-3}, {0.75, 0.7, 4e-3}};
  for (int sign : {+1, -1}) {
    state::vector_t par;
    par[state::TX]   = 0.3;
    par[state::TY]   = -0.2;
    par[state::QOP]  = -1. / 400.;
    double const len = layer_path_length(l, par[state::TX], par[state::TY]);
    double const e0  = energy_of(par[state::QOP], mu);
    auto const mix   = material_step_mixture(par, l, mu, sign, model, t_tracker);
    BOOST_REQUIRE_EQUAL(mix.size(), 2u);
    double em[2];
    for (int k = 0; k < 2; ++k) {
      BOOST_CHECK_EQUAL(mix[k].weight, model[k].weight);
      BOOST_REQUIRE(mix[k].effects);
      auto const& eff = *mix[k].effects;
      double const z  = model[k].kept_fraction;
      double const e1 = energy_of(eff.par[state::QOP], mu);
      // The component alone: same effects on q/p, bit for bit
      auto const alone = material_step_mixture(par, l, mu, sign, {{1., z, model[k].kept_fraction_variance}}, t_tracker);
      BOOST_REQUIRE(alone[0].effects);
      BOOST_CHECK_EQUAL(eff.par[state::QOP], alone[0].effects->par[state::QOP]);
      BOOST_CHECK_EQUAL(eff.noise(state::QOP, state::QOP), alone[0].effects->noise(state::QOP, state::QOP));
      BOOST_CHECK_EQUAL(eff.energy_change, alone[0].effects->energy_change);
      BOOST_CHECK_EQUAL(eff.energy_variance, alone[0].effects->energy_variance);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(eff.F(state::QOP, j), alone[0].effects->F(state::QOP, j));
      }
      // Energies: along the motion E1 = z Ec, Ec after the ionisation of E0; against it the ionisation gain of E0 / z
      // (e1 recomputed from q/p, the iteration stops at 1e-14 of E: a few hundred roundings)
      auto const ion = material_step_mixture(par, l, mu, sign, {{1.}}, t_tracker);
      if (sign > 0) {
        double const ec = e0 + ion[0].effects->energy_change;
        BOOST_CHECK(within_roundings(e1, z * ec, 100.));
        em[k] = 0.5 * (e0 + ec);
      } else {
        state::vector_t start = par;
        start[state::QOP]     = -std::abs(mu.charge) / std::sqrt(e0 * e0 / (z * z) - mu.mass * mu.mass);
        auto const gain = material_step_mixture(start, l, mu, sign, {{1.}}, t_tracker);
        BOOST_REQUIRE(gain[0].effects);
        BOOST_CHECK(within_roundings(e1, e0 / z + gain[0].effects->energy_change, 100.));
        em[k] = 0.5 * (e0 / z + e1);
      }
    }
    // The smaller kept fraction loses more energy along the motion, and gives back more against it
    BOOST_CHECK_GT(std::abs(mix[1].effects->energy_change), std::abs(mix[0].effects->energy_change));
    // Scattering: the same for both, at the weighted mean of the midpoint energies (em recomputed from q/p: the
    // angle is compared within 1e4 roundings, 2e-12)
    double const em_mean = 0.25 * em[0] + 0.75 * em[1];
    double const theta      = highland_theta0(std::sqrt(em_mean * em_mean - mu.mass * mu.mass), mu, len,
                                              l.material.radiation_length, t_tracker);
    state::sym_matrix_t const scat = scattering_noise(theta, par[state::TX], par[state::TY]);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        if (i == state::QOP && j == state::QOP) {
          continue;
        }
        BOOST_CHECK_EQUAL(mix[0].effects->noise(i, j), mix[1].effects->noise(i, j));
        BOOST_CHECK(within_roundings(mix[0].effects->noise(i, j), scat(i, j), 1e4));
      }
    }
    // Reduced
    auto const red = reduce_material_mixture(mix);
    BOOST_REQUIRE(red);
    auto const& a    = *mix[0].effects;
    auto const& b    = *mix[1].effects;
    double const qop = 0.25 * a.par[state::QOP] + 0.75 * b.par[state::QOP];
    BOOST_CHECK(within_roundings(red->par[state::QOP], qop, 4.));
    BOOST_CHECK(within_roundings(red->noise(state::QOP, state::QOP),
                                 0.25 * a.noise(state::QOP, state::QOP) + 0.75 * b.noise(state::QOP, state::QOP)
                                     + 0.25 * (a.par[state::QOP] - qop) * (a.par[state::QOP] - qop)
                                     + 0.75 * (b.par[state::QOP] - qop) * (b.par[state::QOP] - qop),
                                 8.));
    BOOST_CHECK(within_roundings(red->F(state::QOP, state::QOP),
                                 0.25 * a.F(state::QOP, state::QOP) + 0.75 * b.F(state::QOP, state::QOP), 4.));
    BOOST_CHECK(within_roundings(red->noise(state::TX, state::TX), a.noise(state::TX, state::TX), 4.));
  }
  // A component that stops is dropped: a proton of 300 MeV/c (47 MeV of kinetic energy) crosses 4 mm of graphite
  // with the ionisation, losing about 10 MeV, and stops if it then keeps 90% of its energy
  using sand::tracker::kalman::test::proton;
  state::vector_t slow;
  slow[state::QOP] = 1. / 300.;
  auto const mix = material_step_mixture(slow, l, proton, +1, {{0.5}, {0.5, 0.9, 0.}}, t_tracker);
  BOOST_REQUIRE(mix[0].effects);
  BOOST_CHECK(!mix[1].effects);
  auto const red = reduce_material_mixture(mix);
  BOOST_REQUIRE(red);
  check_identical(*red, *mix[0].effects);
  // and its scattering is that of the component left alone
  auto const alone = material_step_mixture(slow, l, proton, +1, {{1.}}, t_tracker);
  check_identical(*red, *alone[0].effects);
}

// A component with a kept fraction z (the form of a bremsstrahlung component): along the motion E1 = z Ec, Ec being
// the energy after the continuous loss; against the motion the energy is divided by z first, so a forward and a
// backward step are inverse; the noise of z is (d(q/p)/dE)^2 Ec^2 var(z) on the output; the Jacobian agrees with
// finite differences.
BOOST_AUTO_TEST_CASE(kept_fraction_component) {
  sand::material_layer const l = graphite(0., 4.);
  double const z = 0.9, vz = 0.01;
  energy_loss_mixture const ion{{1.}};
  energy_loss_mixture const frac{{1., z, vz}};
  state::vector_t par;
  par[state::TX]   = 0.3;
  par[state::TY]   = -0.2;
  par[state::QOP]  = -1. / 600.;
  double const len = layer_path_length(l, par[state::TX], par[state::TY]);
  double const e0  = energy_of(par[state::QOP], mu);

  // Along the motion: the continuous part is that of the ionisation alone, then E1 = z Ec
  auto const fi = material_step_mixture(par, l, mu, +1, ion, t_tracker);
  auto const ff = material_step_mixture(par, l, mu, +1, frac, t_tracker);
  BOOST_REQUIRE(fi[0].effects && ff[0].effects);
  double const ec = e0 + fi[0].effects->energy_change;
  double const e1 = energy_of(ff[0].effects->par[state::QOP], mu);
  BOOST_CHECK(within_roundings(e1, z * ec, 100.));
  BOOST_CHECK(within_roundings(ff[0].effects->energy_change, z * ec - e0, 100., e0));
  BOOST_CHECK_LT(ff[0].effects->par[state::QOP], 0.); // the charge sign is kept
  // Noise: the ionisation term at the midpoint, the same as without z, plus that of z on E1
  double const p1    = std::sqrt(e1 * e1 - mu.mass * mu.mass);
  double const dq_e1 = e1 / (p1 * p1 * p1);
  BOOST_CHECK(within_roundings(ff[0].effects->noise(state::QOP, state::QOP),
                               fi[0].effects->noise(state::QOP, state::QOP) + dq_e1 * dq_e1 * ec * ec * vz, 100.));
  BOOST_CHECK(within_roundings(ff[0].effects->energy_variance, fi[0].effects->energy_variance + ec * ec * vz, 8.));
  // The scattering is the same: z applies after the midpoint of the continuous part
  BOOST_CHECK_EQUAL(ff[0].effects->noise(state::TX, state::TX), fi[0].effects->noise(state::TX, state::TX));

  // Against the motion from the result: back to the initial state, to the precision of the iteration (1e-14 of E,
  // twice, and a few roundings)
  auto const bf = material_step_mixture(ff[0].effects->par, l, mu, -1, frac, t_tracker);
  BOOST_REQUIRE(bf[0].effects);
  BOOST_CHECK(within_roundings(energy_of(bf[0].effects->par[state::QOP], mu), e0, 100.));
  BOOST_CHECK(within_roundings(bf[0].effects->energy_change, -ff[0].effects->energy_change, 100., e0));
  // Against the motion, the noise of z is var(Ein / z) = Ein^2 var(z) / z^4 on the energy Ec = Ein / z before the
  // continuous gain, carried to the output by dEout/dEc. That derivative is taken from the q/p row of the Jacobian of
  // the same step with var(z) = 0: F(q/p, q/p) = (Eout pin^3) / (Ein pout^3) dEout/dEc / z.
  auto const bz = material_step_mixture(ff[0].effects->par, l, mu, -1, {{1., z, 0.}}, t_tracker);
  BOOST_REQUIRE(bz[0].effects);
  double const ein     = e1;
  double const pin     = p1;
  double const eout    = energy_of(bz[0].effects->par[state::QOP], mu);
  double const pout    = std::sqrt(eout * eout - mu.mass * mu.mass);
  double const dout_dc =
      bz[0].effects->F(state::QOP, state::QOP) * z * ein * pout * pout * pout / (eout * pin * pin * pin);
  double const dq_out  = eout / (pout * pout * pout);
  double const z_term  = bf[0].effects->noise(state::QOP, state::QOP) - bz[0].effects->noise(state::QOP, state::QOP);
  // the difference of two noises that differ by about 10%: 1e3 roundings
  BOOST_CHECK(within_roundings(z_term, dq_out * dq_out * dout_dc * dout_dc * ein * ein * vz / (z * z * z * z), 1e3));
  BOOST_CHECK_EQUAL(bf[0].effects->energy_variance, bz[0].effects->energy_variance + (ein / z) * (ein / z) * vz);

  // Jacobian of the step with z against central finite differences, both directions, with the steps and the
  // criterion of jacobian_vs_finite_differences
  for (int sign : {+1, -1}) {
    auto const ref = material_step_mixture(par, l, mu, sign, frac, t_tracker);
    BOOST_REQUIRE(ref[0].effects);
    double const eps[state::s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
    for (unsigned int j = 0; j < state::s_dim; ++j) {
      state::vector_t up = par, dn = par;
      up[j] += eps[j];
      dn[j] -= eps[j];
      auto const ru = material_step_mixture(up, l, mu, sign, frac, t_tracker);
      auto const rd = material_step_mixture(dn, l, mu, sign, frac, t_tracker);
      BOOST_REQUIRE(ru[0].effects && rd[0].effects);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        double const fd    = (ru[0].effects->par[i] - rd[0].effects->par[i]) / (2. * eps[j]);
        double const scale = std::max(1., std::abs(fd));
        BOOST_CHECK_MESSAGE(std::abs(ref[0].effects->F(i, j) - fd) < 1e-4 * scale,
                            "sign " << sign << " F(" << i << "," << j << ") = " << ref[0].effects->F(i, j) << " vs "
                                    << fd);
      }
    }
  }
}

// The implicit-midpoint iteration of the energy loss: a few iterations for a muon and a proton crossing a thin layer,
// in both directions, with the converged energy solving the midpoint equation to the tolerance of the iteration; slow
// convergence at the end of the range. The number of iterations is checked through the maximum: no result with n - 1
// iterations, the converged energy, bit for bit, with n.
BOOST_AUTO_TEST_CASE(implicit_midpoint_iterations) {
  using sand::tracker::kalman::detail::midpoint_iteration;
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  double const len             = 4.;
  auto energy                  = [](double p, const sand::particle& particle) {
    return std::sqrt(p * p + particle.mass * particle.mass);
  };
  auto dedx = [&](double e, const sand::particle& particle) {
    return bethe_bloch(std::sqrt(e * e - particle.mass * particle.mass), particle, l);
  };
  // The iteration with the maximum of the material step, 200 iterations; it converges in exactly n iterations if it
  // gives no result with n - 1 and the same energy with n
  auto const midpoint = [&](double e, const sand::particle& particle, int sign) {
    return midpoint_iteration(e, particle, l, len, sign, 200);
  };
  auto const converges_in = [&](double e, const sand::particle& particle, int sign, int n) {
    auto const full = midpoint(e, particle, sign);
    BOOST_REQUIRE(full);
    BOOST_CHECK(!midpoint_iteration(e, particle, l, len, sign, n - 1));
    auto const exact = midpoint_iteration(e, particle, l, len, sign, n);
    BOOST_REQUIRE(exact);
    BOOST_CHECK_EQUAL(*exact, *full);
    return *full;
  };
  // Typical cases: number of iterations, the same in both directions (deterministic: exact counts)
  struct typical {
    sand::particle particle;
    double p;
    int iterations;
  };
  for (auto const& c : {typical{mu, 1000., 3}, typical{mu, 300., 4}, typical{proton, 500., 7}}) {
    double const e0 = energy(c.p, c.particle);
    for (int sign : {+1, -1}) {
      double const e1 = converges_in(e0, c.particle, sign, c.iterations);
      // Converged: E1 = E0 - sign L dE/dx(Em) to the tolerance of the iteration, 1e-14 E0 (the last correction),
      // within a few roundings of E0
      double const em = 0.5 * (e0 + e1);
      BOOST_CHECK(std::abs(e1 - (e0 - sign * len * dedx(em, c.particle))) <= 1e-14 * e0 + 8. * s_eps * e0);
      // and it is the energy of the material step
      state::vector_t par;
      par[state::QOP] = 1. / c.p;
      auto const fx = material_step_mixture(par, l, c.particle, sign, {{1.}}, t_tracker);
      BOOST_REQUIRE(fx[0].effects);
      double const p = std::abs(c.particle.charge) / fx[0].effects->par[state::QOP];
      BOOST_CHECK(within_roundings(energy(p, c.particle), e1, 100.));
    }
  }

  // A proton of 100 MeV/c (5.3 MeV of kinetic energy) at the end of its range, against the motion through 4 mm of
  // graphite: the explicit start overshoots (the contraction factor L |f'| / 2 is above 1 at the start), and the
  // iteration then converges slowly, with a contraction factor of about 0.56 at the solution. It converges, in 52
  // iterations (none with 51), to the solution of the midpoint equation, and the material step gives that energy.
  double const e0 = energy(100., proton);
  double const h  = 1e-4 * (e0 - proton.mass);
  double const fp = (dedx(e0 + h, proton) - dedx(e0 - h, proton)) / (2. * h);
  BOOST_CHECK_GT(0.5 * len * std::abs(fp), 1.);
  double const e1  = converges_in(e0, proton, -1, 52);
  double const em  = 0.5 * (e0 + e1);
  double const hm  = 1e-4 * (em - proton.mass);
  double const fpm = (dedx(em + hm, proton) - dedx(em - hm, proton)) / (2. * hm);
  BOOST_CHECK_LT(0.5 * len * std::abs(fpm), 0.6);
  BOOST_CHECK(std::abs(e1 - (e0 + len * dedx(em, proton))) <= 1e-14 * e0 + 8. * s_eps * e0);
  state::vector_t slow;
  slow[state::QOP] = 1. / 100.;
  auto const back = material_step(slow, l, proton, -1, t_tracker);
  BOOST_REQUIRE(back);
  BOOST_CHECK(within_roundings(energy(std::abs(proton.charge) / back->par[state::QOP], proton), e1, 100.));

  // Along the motion the same proton stops: no result, and none from the material step
  BOOST_CHECK(!midpoint(e0, proton, +1));
  BOOST_CHECK(!material_step(slow, l, proton, +1, t_tracker));
}

// The material step rejects a model that is not a mixture.
BOOST_AUTO_TEST_CASE(material_step_mixture_checks_model) {
  sand::material_layer const l = graphite(0., 4.);
  state::vector_t par;
  par[state::QOP]   = -1. / 500.;
  double const qnan = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{0.}}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{qnan}}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0., 0.}}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., qnan, 0.}}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0.9, -0.01}}, t_tracker), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0.9, qnan}}, t_tracker), std::invalid_argument);
  // A straight track: every component unchanged, with its weight
  state::vector_t straight;
  auto const none = material_step_mixture(straight, l, mu, +1, {{0.25}, {0.75, 0.5, 0.1}}, t_tracker);
  BOOST_REQUIRE_EQUAL(none.size(), 2u);
  for (auto const& c : none) {
    BOOST_REQUIRE(c.effects);
    BOOST_CHECK_EQUAL(c.effects->par[state::QOP], 0.);
    BOOST_CHECK_EQUAL(c.effects->noise(state::QOP, state::QOP), 0.);
    BOOST_CHECK_EQUAL(c.effects->energy_change, 0.);
  }
}

// The mixtures hold up to max_energy_loss_components components, with no heap allocation: a full mixture goes through
// the step and the reduction, and one more component is an error: std::length_error from add_component(), the
// std::bad_alloc of boost::container::static_vector from the construction from a list.
BOOST_AUTO_TEST_CASE(mixture_capacity) {
  BOOST_CHECK_EQUAL(max_energy_loss_components, 6u);
  BOOST_CHECK_EQUAL(energy_loss_mixture::capacity(), max_energy_loss_components);
  BOOST_CHECK_EQUAL(sand::tracker::kalman::material_mixture::capacity(), max_energy_loss_components);
  sand::material_layer const l = graphite(0., 4.);
  state::vector_t par;
  par[state::QOP] = -1. / 500.;
  energy_loss_mixture full;
  for (std::size_t k = 0; k < max_energy_loss_components; ++k) {
    add_component(full, {1. / max_energy_loss_components, 1. - 0.05 * k, 1e-3});
  }
  BOOST_CHECK_EQUAL(full.size(), max_energy_loss_components);
  auto const mix = material_step_mixture(par, l, mu, +1, full, t_tracker);
  BOOST_REQUIRE_EQUAL(mix.size(), max_energy_loss_components);
  for (auto const& c : mix) {
    BOOST_CHECK(c.effects);
  }
  BOOST_CHECK(reduce_material_mixture(mix));
  BOOST_CHECK_THROW(add_component(full, {0.1}), std::length_error);
  BOOST_CHECK_EQUAL(full.size(), max_energy_loss_components);
  BOOST_CHECK_THROW((energy_loss_mixture{{0.1}, {0.1}, {0.1}, {0.1}, {0.1}, {0.1}, {0.1}}), std::bad_alloc);
  material_effects const a = synthetic_effects(-1. / 500., 1.);
  BOOST_CHECK_THROW(
      (sand::tracker::kalman::material_mixture{{0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}}),
      std::bad_alloc);
  // add_component() checks the capacity of the mixture of material effects too
  sand::tracker::kalman::material_mixture effects;
  for (std::size_t k = 0; k < max_energy_loss_components; ++k) {
    add_component(effects, {1. / max_energy_loss_components, a});
  }
  BOOST_CHECK_THROW(add_component(effects, {0.1, a}), std::length_error);
  BOOST_CHECK_EQUAL(effects.size(), max_energy_loss_components);
}

// energy_loss_sign(): +1 (energy lost) when the propagation goes along the motion, sign(z_to - z_from) == direction;
// -1 (energy gained) against it. Equal planes count as a step towards larger z: +1 for direction +1, -1 for -1.
BOOST_AUTO_TEST_CASE(energy_loss_sign_cases) {
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::downstream, 100., 200.), +1);
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::downstream, 200., 100.), -1);
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::upstream, 200., 100.), +1);
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::upstream, 100., 200.), -1);
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::downstream, 150., 150.), +1);
  BOOST_CHECK_EQUAL(energy_loss_sign(z_direction::upstream, 150., 150.), -1);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
