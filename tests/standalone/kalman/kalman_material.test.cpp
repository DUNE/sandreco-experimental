#define BOOST_TEST_MODULE kalman_material
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include "kalman_test_helpers.hpp"
#include <tracker_kalman/material_step.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>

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
  /// Largest Runge-Kutta step of the tests that do not need a specific one [mm]
  double constexpr max_step = 50.;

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
  void check_identical(const std::optional<propagation>& a, const std::optional<propagation>& b) {
    BOOST_REQUIRE(a && b);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(a->state.par[i], b->state.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(a->jacobian(i, j), b->jacobian(i, j));
        BOOST_CHECK_EQUAL(a->state.cov(i, j), b->state.cov(i, j));
      }
    }
  }

  double const s_eps = std::numeric_limits<double>::epsilon();

  /// |a - b| within n roundings of the larger of |a| and |b|: for values computed with the same formula in another
  /// order of the operations, n of the order of the number of operations.
  bool within_roundings(double a, double b, double n) {
    return std::abs(a - b) <= n * s_eps * std::max(std::abs(a), std::abs(b));
  }

  /// Energy of the particle from q/p
  double energy_of(double qop, const sand::particle& particle) {
    double const p = std::abs(particle.charge) / std::abs(qop);
    return std::sqrt(p * p + particle.mass * particle.mass);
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

// The traversed radiation lengths are checked where they are used: negative, NaN or infinite values are rejected by
// material_step() and, before any computation, by propagate_to_plane(), also when no layer is crossed. Zero is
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
    BOOST_CHECK_THROW(propagate_to_plane(in, 1000., mu, bad, {bf, mb, max_step}), std::invalid_argument);
    BOOST_CHECK_THROW(propagate_to_plane(in, 100., mu, bad, {bf, mb, max_step}), std::invalid_argument); // no layer
    BOOST_CHECK_THROW(check_traversed_radiation_lengths(bad, "test"), std::invalid_argument);
  }
  BOOST_CHECK(material_step(par, l, mu, +1, 0.));
  BOOST_CHECK(propagate_to_plane(in, 1000., mu, 0., {bf, mb, max_step}));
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
  // the new q/p keeps its sign and the noise is Highland with |q| = 2 at the midpoint momentum.
  state::vector_t par;
  par[state::TX]  = 0.1;
  par[state::TY]  = -0.2;
  par[state::QOP] = -2. / p;
  auto const res = material_step(par, l, alpha, +1, t_tracker);
  BOOST_REQUIRE(res);
  double const len = layer_path_length(l, par[state::TX], par[state::TY]);
  BOOST_CHECK_LT(res->par[state::QOP], 0.);
  double const e1 = energy_of(res->par[state::QOP], alpha);
  BOOST_CHECK_CLOSE(e1 - e, -len * bethe_bloch(p, alpha, l), 0.1);
  double const em = 0.5 * (e + e1), pm = std::sqrt(em * em - m * m);
  auto const q = scattering_noise(highland_theta0(pm, alpha, len, l.material.radiation_length, t_tracker),
                                  par[state::TX], par[state::TY]);
  BOOST_CHECK_CLOSE(res->noise(state::TX, state::TX), q(state::TX, state::TX), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(state::TY, state::TY), q(state::TY, state::TY), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(state::TX, state::TY), q(state::TX, state::TY), 1e-10);
  // A unit charge with the same q/p has half the momentum, and loses more energy (lower beta)
  auto const unit = material_step(par, l, alpha_q1, +1, t_tracker);
  BOOST_REQUIRE(unit);
  double const unit_change = energy_of(unit->par[state::QOP], alpha_q1) - energy_of(par[state::QOP], alpha_q1);
  BOOST_CHECK_CLOSE(unit_change, -len * bethe_bloch(p / 2., alpha_q1, l), 0.1);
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

// Electrons and positrons are outside the energy-loss model: they are rejected in material_step() and at the entry of
// propagate_to_plane(), whether layers are crossed or not. The muon is accepted. Without material the hypothesis only
// enters the time of flight, and the electron is accepted.
BOOST_AUTO_TEST_CASE(electrons_rejected) {
  using sand::tracker::kalman::test::electron;
  using sand::tracker::kalman::test::proton;
  sand::particle const positron{-11, "e+", electron.mass, 1., "Lepton"};

  sand::material_layer const l = graphite(0.);
  state::vector_t par;
  par[state::QOP] = -1. / 500.;

  for (auto const& particle : {electron, positron}) {
    BOOST_CHECK(rejected_until_issue_174([&] { reject_electron(particle, "test"); }));
    BOOST_CHECK(rejected_until_issue_174([&] { material_step(par, l, particle, +1, t_tracker); }));
  }
  for (auto const& particle : {mu, proton, alpha}) {
    BOOST_CHECK_NO_THROW(reject_electron(particle, "test"));
    BOOST_CHECK(material_step(par, l, particle, +1, t_tracker));
  }

  // propagate_to_plane(): rejected before any computation, also when no layer is crossed
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  auto const in = make_state(0., 0., 0.1, 0., -1. / 500., 0.);
  sand::material_map const layers(ten_layers());
  sand::material_map const empty({});
  for (auto* mb : {&layers, &empty}) {
    BOOST_CHECK(
        rejected_until_issue_174([&] { propagate_to_plane(in, 1100., electron, t_tracker, {bf, *mb, max_step}); }));
    BOOST_CHECK(propagate_to_plane(in, 1100., mu, t_tracker, {bf, *mb, max_step}));
  }
  BOOST_CHECK(detail::propagate_to_plane_without_material(in, 1100., electron, bf, max_step));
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
      auto const res  = material_step(par, l, particle, +1, t_tracker);
      BOOST_REQUIRE(res);
      double const len = layer_path_length(l, par[state::TX], par[state::TY]);
      // The middle energy of the library, bit for bit: the scattering noise below is compared exactly
      double const e0 = energy_of(qop, particle);
      auto const e1   = detail::energy_after_layer(e0, particle, l, len, +1, 200);
      BOOST_REQUIRE(e1);
      double const em  = 0.5 * (e0 + *e1);
      double const pm  = std::sqrt(em * em - particle.mass * particle.mass);
      double const q   = qop > 0 ? 1. : -1.;
      double const var = bohr_energy_variance(pm, particle, l, len);
      BOOST_CHECK_GT(var, 0.);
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
  auto const res                 = propagate_to_plane(in, 1000., mu, t_tracker, {bf, mb, max_step});
  BOOST_REQUIRE(res);
  // the material step as the propagator does it, to get its noise
  auto const seg = detail::propagate_to_plane_without_material(in, 500., mu, bf, max_step);
  BOOST_REQUIRE(seg);
  auto const mat = material_step(seg->state.par, graphite(500.), mu, +1, t_tracker);
  BOOST_REQUIRE(mat);
  BOOST_CHECK_GT(mat->noise(state::QOP, state::QOP), 0.);
  state::sym_matrix_t const transported = ROOT::Math::Similarity(res->jacobian, in.cov);
  // q/p is constant in the field, so the noise reaches the end plane unchanged; the difference of two numbers of order
  // 1e-10 computed in different orders, with the noise about 1e-14: tolerance 1e-6 relative on the noise
  BOOST_CHECK_CLOSE(res->state.cov(state::QOP, state::QOP) - transported(state::QOP, state::QOP),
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
    auto const fw   = material_step(par, l, particle, +1, t_tracker);
    BOOST_REQUIRE(fw);
    auto const bw = material_step(fw->par, l, particle, -1, t_tracker);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->noise(state::QOP, state::QOP), 0.);
    BOOST_CHECK_GT(bw->noise(state::QOP, state::QOP), 0.);
    // Same midpoint up to the convergence of the iteration (1e-14 of E): 1e-10 relative
    BOOST_CHECK_CLOSE(bw->noise(state::QOP, state::QOP), fw->noise(state::QOP, state::QOP), 1e-8);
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
    auto const fw = propagate_to_plane(in, z1, proton, t_tracker, {bf, mb, max_step});
    BOOST_REQUIRE(fw);
    auto back_in  = fw->state;
    back_in.cov   = state::sym_matrix_t();
    auto const bw = propagate_to_plane(back_in, 0., proton, t_tracker, {bf, mb, max_step});
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->state.cov(state::QOP, state::QOP), 0.);
    BOOST_CHECK_GT(bw->state.cov(state::QOP, state::QOP), 0.);
    BOOST_CHECK_CLOSE(bw->state.cov(state::QOP, state::QOP), fw->state.cov(state::QOP, state::QOP), 1e-8);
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
  double constexpr step = 20.;
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    sand::material_map const mb({graphite(0.), graphite(0.5 * z1), graphite(z1)});
    auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0., dir);
    auto const fw = propagate_to_plane(in, z1, mu, t_tracker, {bf, mb, step});
    BOOST_REQUIRE(fw);
    auto const bw = propagate_to_plane(fw->state, 0., mu, t_tracker, {bf, mb, step});
    BOOST_REQUIRE(bw);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      if (i == state::QOP) {
        BOOST_CHECK_CLOSE(bw->state.par[i], in.par[i], 1e-4); // percent: relative 1e-6
      } else {
        BOOST_CHECK_SMALL(bw->state.par[i] - in.par[i], 1e-7);
      }
    }
    // The layer on the starting plane of the forward pass is not crossed: same result without it
    sand::material_map const without_first({graphite(0.5 * z1), graphite(z1)});
    auto const no_first = propagate_to_plane(in, z1, mu, t_tracker, {bf, without_first, step});
    BOOST_REQUIRE(no_first);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(no_first->state.par[i], fw->state.par[i]);
    }
  }
}

// Forward through several layers and back gives the initial q/p; a backward-moving particle propagated towards
// smaller z loses energy.
BOOST_AUTO_TEST_CASE(energy_loss_direction) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  sand::material_map const mb(ten_layers());
  auto const in = make_state(10., -20., 0.2, -0.1, -1. / 500., 0.);
  auto const fw = propagate_to_plane(in, 1100., mu, t_tracker, {bf, mb, max_step});
  BOOST_REQUIRE(fw);
  BOOST_CHECK_GT(std::abs(fw->state.par[state::QOP]), std::abs(in.par[state::QOP])); // lost momentum
  BOOST_CHECK_LT(fw->state.par[state::QOP], 0.);                                     // kept the charge sign
  auto const bw = propagate_to_plane(fw->state, 0., mu, t_tracker, {bf, mb, max_step});
  BOOST_REQUIRE(bw);
  BOOST_CHECK_CLOSE(bw->state.par[state::QOP], in.par[state::QOP], 1e-4); // percent: relative 1e-6

  sand::material_map const mb_neg(ten_layers(-1.));
  auto const back_in = make_state(0., 0., 0.1, 0.1, 1. / 500., 0., -1);
  auto const back    = propagate_to_plane(back_in, -1100., mu, t_tracker, {bf, mb_neg, max_step});
  BOOST_REQUIRE(back);
  BOOST_CHECK_GT(std::abs(back->state.par[state::QOP]), std::abs(back_in.par[state::QOP]));
  BOOST_CHECK_GT(back->state.par[state::QOP], 0.);
  // Same particle, propagated against its motion towards larger z: it gains energy.
  sand::material_map const forward_layers(ten_layers());
  auto const against = propagate_to_plane(back_in, 1100., mu, t_tracker, {bf, forward_layers, max_step});
  BOOST_REQUIRE(against);
  BOOST_CHECK_LT(std::abs(against->state.par[state::QOP]), std::abs(back_in.par[state::QOP]));
}

// A slow muon stops in a thick layer: no result.
BOOST_AUTO_TEST_CASE(stopping_particle) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0., 0.));
  sand::material_map const mb({graphite(50., 100.)});
  BOOST_CHECK(!propagate_to_plane(make_state(0., 0., 0., 0., 1. / 50., 0.), 200., mu, t_tracker, {bf, mb, max_step}));
  BOOST_CHECK(propagate_to_plane(make_state(0., 0., 0., 0., 1. / 500., 0.), 200., mu, t_tracker, {bf, mb, max_step}));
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
  auto const ref = detail::propagate_to_plane_without_material(in, 1500., mu, bf, max_step);
  BOOST_REQUIRE(ref);
  for (auto* mb : {&empty, &outside}) {
    auto const res = propagate_to_plane(in, 1500., mu, t_tracker, {bf, *mb, max_step});
    BOOST_REQUIRE(res);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(res->state.par[i], ref->state.par[i]);
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(res->state.cov(i, j), ref->state.cov(i, j));
        BOOST_CHECK_EQUAL(res->jacobian(i, j), ref->jacobian(i, j));
      }
    }
  }
}

// Jacobian with field and material against central finite differences, for a particle moving along +z and -z, and
// for propagation along and against the motion: a muon, and an alpha (|q| = 2), for which the q/p row of the material
// step uses p = |q| / |q/p|.
BOOST_AUTO_TEST_CASE(jacobian_vs_finite_differences) {
  sand::uniform_field const bf(sand::dir_3d(0.6, 0.05, -0.02));
  double constexpr step = 10.;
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
        auto const ref = propagate_to_plane(in, z, pcase.particle, t_tracker, {bf, mb, step});
        BOOST_REQUIRE(ref);
        double const eps[state::s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
        for (unsigned int j = 0; j < state::s_dim; ++j) {
          auto up = in, dn = in;
          up.par[j] += eps[j];
          dn.par[j] -= eps[j];
          auto const ru = propagate_to_plane(up, z, pcase.particle, t_tracker, {bf, mb, step});
          auto const rd = propagate_to_plane(dn, z, pcase.particle, t_tracker, {bf, mb, step});
          BOOST_REQUIRE(ru && rd);
          for (unsigned int i = 0; i < state::s_dim; ++i) {
            double const fd    = (ru->state.par[i] - rd->state.par[i]) / (2. * eps[j]);
            double const scale = std::max(1., std::abs(fd));
            BOOST_CHECK_MESSAGE(std::abs(ref->jacobian(i, j) - fd) < 1e-4 * scale,
                                pcase.name << " dir " << dir << " along " << along << " F(" << i << "," << j
                                           << ") = " << ref->jacobian(i, j) << " vs " << fd);
          }
        }
      }
    }
  }
}

// Toy Monte Carlo: true tracks scattered at each layer with the Highland angle, and with the mean energy loss plus a
// Gaussian fluctuation of variance bohr_energy_variance() at the middle energy; the library propagates the mean state
// with its covariance. The pulls at the end must be standard normal, q/p included: a 1 GeV/c muon (kappa about 1e-3)
// and a 600 MeV/c proton (kappa about 0.5). The energy fluctuations use their own random sequence, so the scattering of
// the muon is the same as without them.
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
    // straight line of the start
    double const track = mb.radiation_lengths(in.position(), in.direction(), z_end);
    auto const mean    = propagate_to_plane(in, z_end, pc.particle, track, {bf, mb, max_step});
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
        auto const r = detail::propagate_to_plane_without_material(truth, l.z, pc.particle, bf, max_step);
        BOOST_REQUIRE(r);
        auto const ms = material_step(r->state.par, l, pc.particle, +1, track);
        BOOST_REQUIRE(ms);
        truth     = r->state;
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
        double const after    = std::sqrt(p1 * p1 + m * m);
        double const em       = 0.5 * (energy_of(r->state.par[state::QOP], pc.particle) + after);
        double const length   = layer_path_length(l, r->state.par[state::TX], r->state.par[state::TY]);
        double const variance = bohr_energy_variance(std::sqrt(em * em - m * m), pc.particle, l, length);
        double const e1       = after + std::sqrt(variance) * g_energy(rng_energy);
        truth.par[state::QOP] = q / std::sqrt(e1 * e1 - m * m);
      }
      auto const end = detail::propagate_to_plane_without_material(truth, z_end, pc.particle, bf, max_step);
      BOOST_REQUIRE(end);
      for (int i = 0; i < 5; ++i) {
        double const pull =
            (end->state.par[idx[i]] - mean->state.par[idx[i]]) / std::sqrt(mean->state.cov(idx[i], idx[i]));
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

// The noise uses the radiation lengths given to propagate_to_plane(): through the first half of the layers, with those
// of that half the slope noise is smaller than with those of all the ten layers. The energy loss does not depend on
// them.
BOOST_AUTO_TEST_CASE(noise_follows_the_radiation_lengths) {
  sand::uniform_field const field(sand::dir_3d(0.6, 0.05, -0.02));
  double constexpr step = 20.;
  sand::material_map const mb(ten_layers());
  auto in = make_state(10., -20., 0.3, -0.2, -1. / 700., 5.);
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    in.cov(i, i) = 1e-2 * (i + 1);
  }
  auto const lengths = [&](double z_to) { return mb.radiation_lengths(in.position(), in.direction(), z_to); };
  BOOST_CHECK_LT(lengths(550.), lengths(1100.));
  auto const half  = propagate_to_plane(in, 550., mu, lengths(550.), {field, mb, step});
  auto const whole = propagate_to_plane(in, 550., mu, lengths(1100.), {field, mb, step});
  BOOST_REQUIRE(half && whole);
  BOOST_CHECK_LT(half->state.cov(state::TY, state::TY), whole->state.cov(state::TY, state::TY));
  BOOST_CHECK_EQUAL(half->state.par[state::QOP], whole->state.par[state::QOP]);
  // The material and the step of the setup are used: without layers, or with another step, the result differs
  auto const with    = propagate_to_plane(in, 1100., mu, lengths(1100.), {field, mb, step});
  auto const without = detail::propagate_to_plane_without_material(in, 1100., mu, field, step);
  auto const coarse  = propagate_to_plane(in, 1100., mu, lengths(1100.), {field, mb, 200.});
  BOOST_REQUIRE(with && without && coarse);
  BOOST_CHECK_GT(std::abs(with->state.par[state::QOP]), std::abs(without->state.par[state::QOP]));
  BOOST_CHECK_GT(with->state.cov(state::TX, state::TX), without->state.cov(state::TX, state::TX));
  BOOST_CHECK_NE(coarse->state.par[state::Y], with->state.par[state::Y]);
}

// The implicit-midpoint iteration of the energy loss: a few iterations for a muon and a proton crossing a thin layer,
// in both directions, with the converged energy solving the midpoint equation to the tolerance of the iteration; slow
// convergence at the end of the range. The number of iterations is checked through the maximum: no result with n - 1
// iterations, the converged energy, bit for bit, with n.
BOOST_AUTO_TEST_CASE(implicit_midpoint_iterations) {
  using sand::tracker::kalman::detail::energy_after_layer;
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
    return energy_after_layer(e, particle, l, len, sign, 200);
  };
  auto const converges_in = [&](double e, const sand::particle& particle, int sign, int n) {
    auto const full = midpoint(e, particle, sign);
    BOOST_REQUIRE(full);
    BOOST_CHECK(!energy_after_layer(e, particle, l, len, sign, n - 1));
    auto const exact = energy_after_layer(e, particle, l, len, sign, n);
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
      par[state::QOP]    = 1. / c.p;
      auto const effects = material_step(par, l, c.particle, sign, t_tracker);
      BOOST_REQUIRE(effects);
      BOOST_CHECK(within_roundings(energy_of(effects->par[state::QOP], c.particle), e1, 100.));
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
