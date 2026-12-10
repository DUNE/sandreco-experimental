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
#include <string>
#include <vector>

using namespace sand::tracker::kalman;
using sand::tracker::kalman::test::alpha;
using sand::tracker::kalman::test::fixed_material;
using sand::tracker::kalman::test::mu;
using sand::tracker::kalman::test::scattering;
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

// Highland with the logarithm on the thickness of the track (issue 185): for constant momentum the squares of the
// angles of the layers add up to the square of the angle of the whole thickness, whatever the layers (materials,
// thicknesses, slopes) and the particle. Only rounding separates the two sides: 1e-12 relative.
BOOST_AUTO_TEST_CASE(highland_on_the_track_thickness) {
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
  for (auto const& hyp : {mu, proton, alpha}) {
    for (double p : {150., 1000., 8000.}) {
      double sum2 = 0.;
      for (auto const& l : layers) {
        double const th = highland_theta0(p, hyp, layer_path_length(l, tx, ty), l.material.radiation_length, big_t);
        sum2 += th * th;
      }
      // The whole thickness as one layer, of any radiation length
      double const whole = highland_theta0(p, hyp, big_t * 100., 100.);
      BOOST_CHECK_CLOSE(sum2, whole * whole, 1e-10); // percent: relative 1e-12
    }
  }
  // The per-layer formula is the special case T <= L/X0: T = 0, or T equal to the thickness of the layer alone
  sand::material_layer const l = layers.front();
  double const len = layer_path_length(l, tx, ty), x0 = l.material.radiation_length;
  BOOST_CHECK_EQUAL(highland_theta0(1000., mu, len, x0, 0.), highland_theta0(1000., mu, len, x0));
  BOOST_CHECK_EQUAL(highland_theta0(1000., mu, len, x0, 0.5 * len / x0), highland_theta0(1000., mu, len, x0));
  // and a thicker track gives a larger angle to the same layer
  BOOST_CHECK_GT(highland_theta0(1000., mu, len, x0, big_t), highland_theta0(1000., mu, len, x0));
}

// The thickness of the track is checked where it is used: negative, NaN or infinite values are rejected by the
// material steps and, before any computation, by propagate() with material, also when no layer is crossed. Zero is
// valid: the formula per layer.
BOOST_AUTO_TEST_CASE(scattering_context_checks) {
  double const qnan            = std::numeric_limits<double>::quiet_NaN();
  double const inf             = std::numeric_limits<double>::infinity();
  sand::material_layer const l = graphite(500.);
  vector_t par;
  par[QOP] = 1. / 1000.;
  uniform_probe bf(0.6, 0., 0.);
  fixed_material mb({l});
  auto const in = make_state(0., 0., 0.1, 0.1, 1. / 1000., 0.);
  for (double bad : {-1e-3, -inf, qnan, inf}) {
    scattering_context const ms{bad};
    BOOST_CHECK_THROW(material_step(par, l, mu, +1, ms), std::invalid_argument);
    BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, energy_loss_model(mu, l, 4.), ms), std::invalid_argument);
    BOOST_CHECK_THROW(propagate(in, 1000., mu, bf.probe, mb.probe, ms, prop), std::invalid_argument);
    BOOST_CHECK_THROW(propagate(in, 100., mu, bf.probe, mb.probe, ms, prop), std::invalid_argument); // no layer
    BOOST_CHECK_THROW(check_scattering_context(ms, "test"), std::invalid_argument);
  }
  BOOST_CHECK(material_step(par, l, mu, +1, scattering_context{0.}));
  BOOST_CHECK(propagate(in, 1000., mu, bf.probe, mb.probe, scattering_context{0.}, prop));
}

// track_thickness(): the sum of L / X0 of the layers between the two planes, with the path length at the slopes of the
// track. In a field-free region the slopes do not change, so the sum is written out by hand, for both directions of
// motion and for a propagation along and against the motion; layers on the plane where the particle enters and
// beyond the other plane are not counted, a layer on the plane where it leaves is (the interval rule of
// crossed_layers()). Rounding only: 1e-14 relative.
BOOST_AUTO_TEST_CASE(track_thickness_by_hand) {
  using sand::tracker::kalman::test::proton;
  uniform_probe none(0., 0., 0.);
  double const tx = 0.25, ty = -0.4, n = std::sqrt(1. + tx * tx + ty * ty);
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    // On the starting plane, two inside (one 10 mm thick), on the target plane, beyond it
    sand::material_layer thick = graphite(dir * 600., 10.);
    fixed_material mb({graphite(0.), graphite(dir * 300.), thick, graphite(z1), graphite(dir * 1200.)});
    double const by_hand = (4. + 10. + 4.) * n / 193.2;
    auto const in        = make_state(5., -3., tx, ty, 1. / 800., 0., dir);
    BOOST_CHECK_CLOSE(track_thickness(in, z1, proton, none.probe, mb.probe, prop), by_hand, 1e-12);
    // Against the motion, from the target plane back to the start: the interval rule depends on the direction of
    // motion only, so the same layers are counted (the fit against the motion gets the T of the fit along it)
    auto back = in;
    back.z    = z1;
    BOOST_CHECK_CLOSE(track_thickness(back, 0., proton, none.probe, mb.probe, prop), by_hand, 1e-12);
  }
  // No layer between the planes: zero
  fixed_material empty({});
  BOOST_CHECK_EQUAL(track_thickness(make_state(0., 0., 0.1, 0.1, 1e-3, 0.), 1000., mu, none.probe, empty.probe, prop),
                    0.);
  // A proton that stops halfway: the remaining layers are counted with the last slopes, so T is the same as without
  // the stop (no field: the slopes do not change)
  fixed_material stop({graphite(100., 100.), graphite(300.), graphite(500.)});
  auto const slow = make_state(0., 0., tx, ty, 1. / 300., 0.);
  BOOST_REQUIRE(!propagate(slow, 600., proton, none.probe, stop.probe, scattering, prop));
  BOOST_CHECK_CLOSE(track_thickness(slow, 600., proton, none.probe, stop.probe, prop), (100. + 4. + 4.) * n / 193.2,
                    1e-12);
}

// In a field the slopes follow the track: track_thickness() is the sum at the slopes of the trajectory of the state
// propagated layer by layer (field and mean energy loss); from the end state back to the start, against the motion,
// the same layers give the same sum. The two walks differ only by the reversibility of the propagation, 1e-7 on the
// slopes at most (round_trip_with_layers_on_planes), so 1e-6 relative on T.
BOOST_AUTO_TEST_CASE(track_thickness_in_a_field) {
  using sand::tracker::kalman::test::proton;
  uniform_probe bf(0.6, 0.05, -0.02);
  fixed_material mb(ten_layers());
  for (auto const& hyp : {mu, proton}) {
    auto const in  = make_state(10., -20., 0.2, -0.1, -1. / 500., 0.);
    double by_hand = 0.;
    state cur      = in;
    for (auto const& l : ten_layers()) {
      auto const seg = propagate(cur, l.z, hyp, bf.probe, prop);
      BOOST_REQUIRE(seg);
      cur = seg->out;
      by_hand += layer_path_length(l, cur.par[TX], cur.par[TY]) / l.material.radiation_length;
      auto const mat = material_step(cur.par, l, hyp, +1, scattering);
      BOOST_REQUIRE(mat);
      cur.par = mat->par;
    }
    double const forward = track_thickness(in, 1100., hyp, bf.probe, mb.probe, prop);
    // The same operations in the same order: equal to the last bit
    BOOST_CHECK_EQUAL(forward, by_hand);
    // The slopes change along the track: T differs from the sum at the initial slopes
    BOOST_CHECK_NE(forward, 10. * layer_path_length(graphite(0.), in.par[TX], in.par[TY]) / 193.2);
    auto const end = propagate(in, 1100., hyp, bf.probe, mb.probe, scattering, prop);
    BOOST_REQUIRE(end);
    double const backward = track_thickness(end->out, 0., hyp, bf.probe, mb.probe, prop);
    BOOST_CHECK_CLOSE(backward, forward, 1e-4); // percent: relative 1e-6
  }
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
  auto const res = material_step(par, l, alpha, +1, scattering);
  BOOST_REQUIRE(res);
  double const len = layer_path_length(l, par[TX], par[TY]);
  BOOST_CHECK_CLOSE(res->energy_change, -len * bethe_bloch(p, alpha, l), 0.1);
  double const e1 = e + res->energy_change, p1 = std::sqrt(e1 * e1 - m * m);
  BOOST_CHECK_CLOSE(res->par[QOP], -2. / p1, 1e-10);
  double const em = e + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
  auto const q = scattering_noise(
      highland_theta0(pm, alpha, len, l.material.radiation_length, scattering.track_thickness), par[TX], par[TY]);
  BOOST_CHECK_CLOSE(res->noise(TX, TX), q(TX, TX), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(TY, TY), q(TY, TY), 1e-10);
  BOOST_CHECK_CLOSE(res->noise(TX, TY), q(TX, TY), 1e-10);
  // A unit charge with the same q/p has half the momentum, and loses more energy (lower beta)
  auto const unit = material_step(par, l, alpha_q1, +1, scattering);
  BOOST_REQUIRE(unit);
  BOOST_CHECK_CLOSE(unit->energy_change, -len * bethe_bloch(p / 2., alpha_q1, l), 0.1);
}

// material_step() rejects an invalid hypothesis, as propagate().
BOOST_AUTO_TEST_CASE(material_step_checks_hypothesis) {
  vector_t par;
  par[QOP]                     = -1. / 500.;
  sand::material_layer const l = graphite(0.);
  double const qnan            = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, 0.}, +1, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, -1.}, +1, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{-1., 1.}, +1, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{qnan, 1.}, +1, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step(par, l, particle_hypothesis{mu.mass, qnan}, +1, scattering), std::invalid_argument);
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

// A hypothesis lighter than s_min_heavy_particle_mass (an electron built by hand) is outside the energy-loss model: it
// is rejected where the model is chosen, in the material steps, and at the entry of propagate() with material, whether
// layers are crossed or not. The muon is accepted. Without material the hypothesis only enters the time of flight, and
// the electron is accepted.
BOOST_AUTO_TEST_CASE(light_hypotheses_rejected) {
  using sand::tracker::kalman::test::proton;
  particle_hypothesis const electron{CLHEP::electron_mass_c2, 1.};
  particle_hypothesis const just_below{std::nextafter(s_min_heavy_particle_mass, 0.), 1.};
  particle_hypothesis const at_threshold{s_min_heavy_particle_mass, 1.};
  // The threshold lies between the electron and the muon, with margin on both sides
  BOOST_CHECK_GT(s_min_heavy_particle_mass, 10. * CLHEP::electron_mass_c2);
  BOOST_CHECK_LT(s_min_heavy_particle_mass, mu.mass / 10.);

  sand::material_layer const l = graphite(0.);
  double const len             = l.thickness;
  vector_t par;
  par[QOP] = -1. / 500.;

  for (auto const& hyp : {electron, just_below, particle_hypothesis{0., 1.}}) {
    BOOST_CHECK(rejected_until_issue_174([&] { energy_loss_model(hyp, l, len); }));
    BOOST_CHECK(rejected_until_issue_174([&] { check_energy_loss_hypothesis(hyp, "test"); }));
    BOOST_CHECK(rejected_until_issue_174([&] { material_step(par, l, hyp, +1, scattering); }));
    BOOST_CHECK(rejected_until_issue_174([&] { material_step_mixture(par, l, hyp, +1, {{1.}}, scattering); }));
    BOOST_CHECK(rejected_until_issue_174([&] { implicit_midpoint_energy(600., hyp, l, len, +1); }));
  }
  for (auto const& hyp : {mu, proton, alpha, at_threshold}) {
    BOOST_CHECK_NO_THROW(check_energy_loss_hypothesis(hyp, "test"));
    BOOST_CHECK_EQUAL(energy_loss_model(hyp, l, len).size(), 1u);
    BOOST_CHECK(material_step(par, l, hyp, +1, scattering));
  }
  // A NaN mass is reported by the checks of the validity of the hypothesis, as before
  BOOST_CHECK_NO_THROW(
      check_energy_loss_hypothesis(particle_hypothesis{std::numeric_limits<double>::quiet_NaN(), 1.}, "test"));

  // propagate() with material: rejected before any computation, also when no layer is crossed
  uniform_probe bf(0.6, 0., 0.);
  auto const in = make_state(0., 0., 0.1, 0., -1. / 500., 0.);
  fixed_material layers(ten_layers());
  fixed_material empty({});
  for (auto* mb : {&layers, &empty}) {
    BOOST_CHECK(
        rejected_until_issue_174([&] { propagate(in, 1100., electron, bf.probe, mb->probe, scattering, prop); }));
    BOOST_CHECK(propagate(in, 1100., mu, bf.probe, mb->probe, scattering, prop));
  }
  BOOST_CHECK(propagate(in, 1100., electron, bf.probe, prop));
  // The validity checks come first: a negative mass gets their message, not the one of issue 174
  BOOST_CHECK_THROW(propagate(in, 1100., particle_hypothesis{-1., 1.}, bf.probe, layers.probe, scattering, prop),
                    std::invalid_argument);
  BOOST_CHECK(!rejected_until_issue_174(
      [&] { propagate(in, 1100., particle_hypothesis{-1., 1.}, bf.probe, layers.probe, scattering, prop); }));

  // A session propagates as propagate(): with its material it rejects the electron, without material it accepts it
  reco_calibration const cal{0.04, 180., 2.5, 12.};
  session with(sand::field_probe(bf.field), sand::material_probe(layers.budget), scattering, prop, cal,
               test::standard_daf());
  BOOST_CHECK(rejected_until_issue_174([&] { with.propagate(in, 1100., electron); }));
  session without(sand::field_probe(bf.field), prop, cal, test::standard_daf());
  BOOST_CHECK(without.propagate(in, 1100., electron));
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
    auto const loss = ionisation_energy_loss(c.p, c.hyp, l, len);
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
      auto const res = material_step(par, l, hyp, +1, scattering);
      BOOST_REQUIRE(res);
      double const m = hyp.mass, p0 = 1. / std::abs(qop), e0 = std::sqrt(p0 * p0 + m * m);
      double const em = e0 + 0.5 * res->energy_change, pm = std::sqrt(em * em - m * m);
      double const len = layer_path_length(l, par[TX], par[TY]);
      double const q   = qop > 0 ? 1. : -1.;
      double const var = ionisation_energy_loss(pm, hyp, l, len).variance;
      BOOST_CHECK_GT(var, 0.);
      // em is the midpoint of the library to the last bits (E0 + E1)/2 against E0 + (E1 - E0)/2: 1e-10 relative
      BOOST_CHECK_CLOSE(res->energy_variance, var, 1e-8);
      double const dq_de = -q * em / (pm * pm * pm);
      BOOST_CHECK_CLOSE(res->noise(QOP, QOP), dq_de * dq_de * var, 1e-8);
      auto const scat = scattering_noise(
          highland_theta0(pm, hyp, len, l.material.radiation_length, scattering.track_thickness), par[TX], par[TY]);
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
  auto const none = material_step(straight, l, mu, +1, scattering);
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
  auto const res   = propagate(in, 1000., mu, bf.probe, mb.probe, scattering, prop);
  BOOST_REQUIRE(res);
  // the material step as the propagator does it, to get its noise
  auto const seg = propagate(in, 500., mu, bf.probe, prop);
  BOOST_REQUIRE(seg);
  auto const mat = material_step(seg->out.par, graphite(500.), mu, +1, scattering);
  BOOST_REQUIRE(mat);
  BOOST_CHECK_GT(mat->noise(QOP, QOP), 0.);
  sym_matrix_t const transported = ROOT::Math::Similarity(res->F, in.cov);
  // q/p is constant in the field, so the noise reaches the end plane unchanged; the difference of two numbers of order
  // 1e-10 computed in different orders, with the noise about 1e-14: tolerance 1e-6 relative on the noise
  BOOST_CHECK_CLOSE(res->out.cov(QOP, QOP) - transported(QOP, QOP), mat->noise(QOP, QOP), 1e-4);
}

// Forward and then backward through the same layers: the covariance grows by the same q/p and scattering noise in both
// directions (the noise is added, not subtracted, when the particle gains energy), for a particle moving along +z and
// -z.
BOOST_AUTO_TEST_CASE(qop_noise_both_directions) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& hyp : {mu, proton}) {
    vector_t par;
    par[TX]       = 0.1;
    par[TY]       = 0.2;
    par[QOP]      = 1. / 400.;
    auto const fw = material_step(par, l, hyp, +1, scattering);
    BOOST_REQUIRE(fw);
    auto const bw = material_step(fw->par, l, hyp, -1, scattering);
    BOOST_REQUIRE(bw);
    BOOST_CHECK_GT(fw->noise(QOP, QOP), 0.);
    BOOST_CHECK_GT(bw->noise(QOP, QOP), 0.);
    // Same midpoint up to the convergence of the iteration (1e-14 of E): 1e-10 relative
    BOOST_CHECK_CLOSE(bw->noise(QOP, QOP), fw->noise(QOP, QOP), 1e-8);
    BOOST_CHECK_CLOSE(bw->energy_variance, fw->energy_variance, 1e-8);
    // The scattering noise too: same midpoint and same thickness of the track in both directions
    BOOST_CHECK_GT(fw->noise(TX, TX), 0.);
    BOOST_CHECK_CLOSE(bw->noise(TX, TX), fw->noise(TX, TX), 1e-8);
    BOOST_CHECK_CLOSE(bw->noise(TY, TY), fw->noise(TY, TY), 1e-8);
    BOOST_CHECK_CLOSE(bw->noise(TX, TY), fw->noise(TX, TY), 1e-8);
  }
  // Same through the propagator, one layer, for both directions of motion. With zero input covariance, var(q/p) on
  // the end plane is the noise of the layer (the field does not change q/p): the forward pass, along the motion, and
  // the backward pass from its result, against the motion, give the same positive value.
  uniform_probe bf(0.6, 0., 0.);
  for (int dir : {+1, -1}) {
    double const z1 = dir * 1000.;
    fixed_material mb({graphite(0.5 * z1)});
    auto const in = make_state(0., 0., 0.1, -0.05, 1. / 400., 0., dir);
    auto const fw = propagate(in, z1, proton, bf.probe, mb.probe, scattering, prop);
    BOOST_REQUIRE(fw);
    auto back_in  = fw->out;
    back_in.cov   = sym_matrix_t();
    auto const bw = propagate(back_in, 0., proton, bf.probe, mb.probe, scattering, prop);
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
    auto const fw = propagate(in, z1, mu, bf.probe, mb.probe, scattering, pc);
    BOOST_REQUIRE(fw);
    auto const bw = propagate(fw->out, 0., mu, bf.probe, mb.probe, scattering, pc);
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
    auto const no_first = propagate(in, z1, mu, bf.probe, without_first.probe, scattering, pc);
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
  auto const fw = propagate(in, 1100., mu, bf.probe, mb.probe, scattering, prop);
  BOOST_REQUIRE(fw);
  BOOST_CHECK_GT(std::abs(fw->out.par[QOP]), std::abs(in.par[QOP])); // lost momentum
  BOOST_CHECK_LT(fw->out.par[QOP], 0.);                              // kept the charge sign
  auto const bw = propagate(fw->out, 0., mu, bf.probe, mb.probe, scattering, prop);
  BOOST_REQUIRE(bw);
  BOOST_CHECK_CLOSE(bw->out.par[QOP], in.par[QOP], 1e-4); // percent: relative 1e-6

  fixed_material mb_neg(ten_layers(-1.));
  auto const back_in = make_state(0., 0., 0.1, 0.1, 1. / 500., 0., -1);
  auto const back    = propagate(back_in, -1100., mu, bf.probe, mb_neg.probe, scattering, prop);
  BOOST_REQUIRE(back);
  BOOST_CHECK_GT(std::abs(back->out.par[QOP]), std::abs(back_in.par[QOP]));
  BOOST_CHECK_GT(back->out.par[QOP], 0.);
  // Same particle, propagated against its motion towards larger z: it gains energy.
  fixed_material forward_layers(ten_layers());
  auto const against = propagate(back_in, 1100., mu, bf.probe, forward_layers.probe, scattering, prop);
  BOOST_REQUIRE(against);
  BOOST_CHECK_LT(std::abs(against->out.par[QOP]), std::abs(back_in.par[QOP]));
}

// A slow muon stops in a thick layer: no result.
BOOST_AUTO_TEST_CASE(stopping_particle) {
  uniform_probe bf(0.6, 0., 0.);
  fixed_material mb({graphite(50., 100.)});
  BOOST_CHECK(!propagate(make_state(0., 0., 0., 0., 1. / 50., 0.), 200., mu, bf.probe, mb.probe, scattering, prop));
  BOOST_CHECK(propagate(make_state(0., 0., 0., 0., 1. / 500., 0.), 200., mu, bf.probe, mb.probe, scattering, prop));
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
    auto const res = propagate(in, 1500., mu, bf.probe, mb->probe, scattering, prop);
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
        auto const ref = propagate(in, z, pcase.hyp, bf.probe, mb.probe, scattering, pc);
        BOOST_REQUIRE(ref);
        double const eps[s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
        for (unsigned int j = 0; j < s_dim; ++j) {
          auto up = in, dn = in;
          up.par[j] += eps[j];
          dn.par[j] -= eps[j];
          auto const ru = propagate(up, z, pcase.hyp, bf.probe, mb.probe, scattering, pc);
          auto const rd = propagate(dn, z, pcase.hyp, bf.probe, mb.probe, scattering, pc);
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
    auto const in = make_state(0., 0., 0.1, -0.05, pc.qop, 0.);
    // The toy and the propagation scatter with the same thickness of the track, that of the ten layers
    scattering_context const track{track_thickness(in, z_end, pc.hyp, bf.probe, mb.probe, prop)};
    auto const mean = propagate(in, z_end, pc.hyp, bf.probe, mb.probe, track, prop);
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
        auto const ms = material_step(r->out.par, l, pc.hyp, +1, track);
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
    check_identical(kf.propagate(in, z, mu, mb.probe, scattering),
                    propagate(in, z, mu, probe, mb.probe, scattering, pc));
  }
  // The material is used: through the ten layers the momentum and the covariance differ from the field-only result.
  auto const with    = kf.propagate(in, 1100., mu, mb.probe, scattering);
  auto const without = kf.propagate(in, 1100., mu);
  BOOST_REQUIRE(with && without);
  BOOST_CHECK_GT(std::abs(with->out.par[QOP]), std::abs(without->out.par[QOP]));
  BOOST_CHECK_GT(with->out.cov(TX, TX), without->out.cov(TX, TX));
  // and the step of the session: with another step the result differs (Runge-Kutta truncation).
  auto const coarse = propagate(in, 1100., mu, probe, mb.probe, scattering, {200., 1e3});
  BOOST_REQUIRE(coarse);
  BOOST_CHECK_NE(coarse->out.par[Y], with->out.par[Y]);
  // An unbound session throws, with material too
  session unbound;
  BOOST_CHECK_THROW(unbound.propagate(in, 1100., mu, mb.probe, scattering), std::logic_error);
}

BOOST_AUTO_TEST_SUITE_END()

namespace {
  double const s_eps = std::numeric_limits<double>::epsilon();

  /// The two material effects are identical, bit for bit
  void check_identical(const material_effects& a, const material_effects& b) {
    BOOST_CHECK_EQUAL(a.energy_change, b.energy_change);
    BOOST_CHECK_EQUAL(a.energy_variance, b.energy_variance);
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(a.par[i], b.par[i]);
      for (unsigned int j = 0; j < s_dim; ++j) {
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
    for (unsigned int i = 0; i < s_dim; ++i) {
      e.par[i] = 0.1 * (i + 1);
      for (unsigned int j = 0; j < s_dim; ++j) {
        e.F(i, j) = k * (i == j ? 1. : 0.01 * (i + 2 * j + 1));
        if (j <= i) {
          e.noise(i, j) = k * 1e-6 * (1 + i + j);
        }
      }
    }
    e.par[QOP]        = qop;
    e.energy_change   = -1000. * k;
    e.energy_variance = 0.3 * k;
    return e;
  }

  /// Energy of the particle from q/p
  double energy_of(double qop, const particle_hypothesis& hyp) {
    double const p = hyp.abs_charge / std::abs(qop);
    return std::sqrt(p * p + hyp.mass * hyp.mass);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(material_mixture)

// The model of every particle supported today has one component of weight 1, the ionisation; material_step() returns
// that component unchanged, bit for bit, in both directions, and nothing for both when the particle stops.
BOOST_AUTO_TEST_CASE(one_component_is_the_identity) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  for (auto const& hyp : {mu, proton, alpha}) {
    auto const model = energy_loss_model(hyp, l, 4.5);
    BOOST_REQUIRE_EQUAL(model.size(), 1u);
    BOOST_CHECK_EQUAL(model[0].weight, 1.);
    BOOST_CHECK_EQUAL(model[0].kept_fraction, 1.);
    BOOST_CHECK_EQUAL(model[0].kept_fraction_variance, 0.);
    for (int sign : {+1, -1}) {
      vector_t par;
      par[TX]          = 0.3;
      par[TY]          = -0.2;
      par[QOP]         = -hyp.abs_charge / (hyp.abs_charge > 1. ? 8000. : 600.); // the alpha of 300 MeV/c stops
      double const len = layer_path_length(l, par[TX], par[TY]);
      auto const mix   = material_step_mixture(par, l, hyp, sign, energy_loss_model(hyp, l, len), scattering);
      BOOST_REQUIRE_EQUAL(mix.size(), 1u);
      BOOST_CHECK_EQUAL(mix[0].weight, 1.);
      BOOST_REQUIRE(mix[0].effects);
      auto const red = reduce_material_mixture(mix);
      auto const one = material_step(par, l, hyp, sign, scattering);
      BOOST_REQUIRE(red && one);
      check_identical(*red, *mix[0].effects);
      check_identical(*one, *mix[0].effects);
    }
  }
  // A proton of 20 MeV/c stops in 4 mm of graphite: no effects for the component, nothing after the reduction
  vector_t slow;
  slow[QOP]      = 1. / 20.;
  auto const mix = material_step_mixture(slow, l, proton, +1, energy_loss_model(proton, l, 4.), scattering);
  BOOST_REQUIRE_EQUAL(mix.size(), 1u);
  BOOST_CHECK(!mix[0].effects);
  BOOST_CHECK(!reduce_material_mixture(mix));
  BOOST_CHECK(!material_step(slow, l, proton, +1, scattering));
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
    double const qop = wa * a.par[QOP] + wb * b.par[QOP];
    double const de  = wa * a.energy_change + wb * b.energy_change;
    BOOST_CHECK(within_roundings(r->par[QOP], qop, 4.));
    BOOST_CHECK(within_roundings(r->energy_change, de, 4.));
    BOOST_CHECK(within_roundings(r->energy_variance,
                                 wa * a.energy_variance + wb * b.energy_variance
                                     + wa * (a.energy_change - de) * (a.energy_change - de)
                                     + wb * (b.energy_change - de) * (b.energy_change - de),
                                 8.));
    for (unsigned int i = 0; i < s_dim; ++i) {
      if (i != QOP) {
        BOOST_CHECK_EQUAL(r->par[i], a.par[i]);
      }
      for (unsigned int j = 0; j < s_dim; ++j) {
        BOOST_CHECK(within_roundings(r->F(i, j), wa * a.F(i, j) + wb * b.F(i, j), 4.));
        double noise = wa * a.noise(i, j) + wb * b.noise(i, j);
        if (i == QOP && j == QOP) {
          noise += wa * (a.par[QOP] - qop) * (a.par[QOP] - qop) + wb * (b.par[QOP] - qop) * (b.par[QOP] - qop);
        }
        BOOST_CHECK(within_roundings(r->noise(i, j), noise, 8.));
      }
    }
    // The spread of the means adds to the variance of q/p: it is larger than the mean of the variances
    BOOST_CHECK_GT(r->noise(QOP, QOP), wa * a.noise(QOP, QOP) + wb * b.noise(QOP, QOP));
  }

  // Three components, weights 0.5, 0.3, 0.2
  double const w[3]                   = {0.5, 0.3, 0.2};
  material_effects const* const e3[3] = {&a, &b, &c};
  auto const r3                       = reduce_material_mixture({{w[0], a}, {w[1], b}, {w[2], c}});
  BOOST_REQUIRE(r3);
  double qop = 0., de = 0., var_qop = 0., var_e = 0.;
  for (int k = 0; k < 3; ++k) {
    qop += w[k] * e3[k]->par[QOP];
    de += w[k] * e3[k]->energy_change;
  }
  for (int k = 0; k < 3; ++k) {
    var_qop += w[k] * (e3[k]->noise(QOP, QOP) + (e3[k]->par[QOP] - qop) * (e3[k]->par[QOP] - qop));
    var_e += w[k] * (e3[k]->energy_variance + (e3[k]->energy_change - de) * (e3[k]->energy_change - de));
  }
  BOOST_CHECK(within_roundings(r3->par[QOP], qop, 6.));
  BOOST_CHECK(within_roundings(r3->energy_change, de, 6.));
  BOOST_CHECK(within_roundings(r3->noise(QOP, QOP), var_qop, 12.));
  BOOST_CHECK(within_roundings(r3->energy_variance, var_e, 12.));
  for (unsigned int i = 0; i < s_dim; ++i) {
    for (unsigned int j = 0; j < s_dim; ++j) {
      BOOST_CHECK(within_roundings(r3->F(i, j), w[0] * a.F(i, j) + w[1] * b.F(i, j) + w[2] * c.F(i, j), 6.));
      if (!(i == QOP && j == QOP)) {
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
  BOOST_CHECK(within_roundings(dropped->par[QOP], direct->par[QOP], 4.));
  BOOST_CHECK(within_roundings(dropped->energy_change, direct->energy_change, 4.));
  BOOST_CHECK(within_roundings(dropped->energy_variance, direct->energy_variance, 8.));
  for (unsigned int i = 0; i < s_dim; ++i) {
    for (unsigned int j = 0; j < s_dim; ++j) {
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
  b.par[TX] += 1e-3;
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
    vector_t par;
    par[TX]          = 0.3;
    par[TY]          = -0.2;
    par[QOP]         = -1. / 400.;
    double const len = layer_path_length(l, par[TX], par[TY]);
    double const e0  = energy_of(par[QOP], mu);
    auto const mix   = material_step_mixture(par, l, mu, sign, model, scattering);
    BOOST_REQUIRE_EQUAL(mix.size(), 2u);
    double em[2];
    for (int k = 0; k < 2; ++k) {
      BOOST_CHECK_EQUAL(mix[k].weight, model[k].weight);
      BOOST_REQUIRE(mix[k].effects);
      auto const& eff = *mix[k].effects;
      double const z  = model[k].kept_fraction;
      double const e1 = energy_of(eff.par[QOP], mu);
      // The component alone: same effects on q/p, bit for bit
      auto const alone =
          material_step_mixture(par, l, mu, sign, {{1., z, model[k].kept_fraction_variance}}, scattering);
      BOOST_REQUIRE(alone[0].effects);
      BOOST_CHECK_EQUAL(eff.par[QOP], alone[0].effects->par[QOP]);
      BOOST_CHECK_EQUAL(eff.noise(QOP, QOP), alone[0].effects->noise(QOP, QOP));
      BOOST_CHECK_EQUAL(eff.energy_change, alone[0].effects->energy_change);
      BOOST_CHECK_EQUAL(eff.energy_variance, alone[0].effects->energy_variance);
      for (unsigned int j = 0; j < s_dim; ++j) {
        BOOST_CHECK_EQUAL(eff.F(QOP, j), alone[0].effects->F(QOP, j));
      }
      // Energies: along the motion E1 = z Ec, Ec after the ionisation of E0; against it the ionisation gain of E0 / z
      // (e1 recomputed from q/p, the iteration stops at 1e-14 of E: a few hundred roundings)
      auto const ion = material_step_mixture(par, l, mu, sign, {{1.}}, scattering);
      if (sign > 0) {
        double const ec = e0 + ion[0].effects->energy_change;
        BOOST_CHECK(within_roundings(e1, z * ec, 100.));
        em[k] = 0.5 * (e0 + ec);
      } else {
        vector_t start  = par;
        start[QOP]      = -mu.abs_charge / std::sqrt(e0 * e0 / (z * z) - mu.mass * mu.mass);
        auto const gain = material_step_mixture(start, l, mu, sign, {{1.}}, scattering);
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
                                              l.material.radiation_length, scattering.track_thickness);
    sym_matrix_t const scat = scattering_noise(theta, par[TX], par[TY]);
    for (unsigned int i = 0; i < s_dim; ++i) {
      for (unsigned int j = 0; j < s_dim; ++j) {
        if (i == QOP && j == QOP) {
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
    double const qop = 0.25 * a.par[QOP] + 0.75 * b.par[QOP];
    BOOST_CHECK(within_roundings(red->par[QOP], qop, 4.));
    BOOST_CHECK(within_roundings(red->noise(QOP, QOP),
                                 0.25 * a.noise(QOP, QOP) + 0.75 * b.noise(QOP, QOP)
                                     + 0.25 * (a.par[QOP] - qop) * (a.par[QOP] - qop)
                                     + 0.75 * (b.par[QOP] - qop) * (b.par[QOP] - qop),
                                 8.));
    BOOST_CHECK(within_roundings(red->F(QOP, QOP), 0.25 * a.F(QOP, QOP) + 0.75 * b.F(QOP, QOP), 4.));
    BOOST_CHECK(within_roundings(red->noise(TX, TX), a.noise(TX, TX), 4.));
  }
  // A component that stops is dropped: a proton of 300 MeV/c (47 MeV of kinetic energy) crosses 4 mm of graphite
  // with the ionisation, losing about 10 MeV, and stops if it then keeps 90% of its energy
  using sand::tracker::kalman::test::proton;
  vector_t slow;
  slow[QOP]      = 1. / 300.;
  auto const mix = material_step_mixture(slow, l, proton, +1, {{0.5}, {0.5, 0.9, 0.}}, scattering);
  BOOST_REQUIRE(mix[0].effects);
  BOOST_CHECK(!mix[1].effects);
  auto const red = reduce_material_mixture(mix);
  BOOST_REQUIRE(red);
  check_identical(*red, *mix[0].effects);
  // and its scattering is that of the component left alone
  auto const alone = material_step_mixture(slow, l, proton, +1, {{1.}}, scattering);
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
  vector_t par;
  par[TX]          = 0.3;
  par[TY]          = -0.2;
  par[QOP]         = -1. / 600.;
  double const len = layer_path_length(l, par[TX], par[TY]);
  double const e0  = energy_of(par[QOP], mu);

  // Along the motion: the continuous part is that of the ionisation alone, then E1 = z Ec
  auto const fi = material_step_mixture(par, l, mu, +1, ion, scattering);
  auto const ff = material_step_mixture(par, l, mu, +1, frac, scattering);
  BOOST_REQUIRE(fi[0].effects && ff[0].effects);
  double const ec = e0 + fi[0].effects->energy_change;
  double const e1 = energy_of(ff[0].effects->par[QOP], mu);
  BOOST_CHECK(within_roundings(e1, z * ec, 100.));
  BOOST_CHECK(within_roundings(ff[0].effects->energy_change, z * ec - e0, 100., e0));
  BOOST_CHECK_LT(ff[0].effects->par[QOP], 0.); // the charge sign is kept
  // Noise: the ionisation term at the midpoint, the same as without z, plus that of z on E1
  double const p1    = std::sqrt(e1 * e1 - mu.mass * mu.mass);
  double const dq_e1 = e1 / (p1 * p1 * p1);
  BOOST_CHECK(within_roundings(ff[0].effects->noise(QOP, QOP),
                               fi[0].effects->noise(QOP, QOP) + dq_e1 * dq_e1 * ec * ec * vz, 100.));
  BOOST_CHECK(within_roundings(ff[0].effects->energy_variance, fi[0].effects->energy_variance + ec * ec * vz, 8.));
  // The scattering is the same: z applies after the midpoint of the continuous part
  BOOST_CHECK_EQUAL(ff[0].effects->noise(TX, TX), fi[0].effects->noise(TX, TX));

  // Against the motion from the result: back to the initial state, to the precision of the iteration (1e-14 of E,
  // twice, and a few roundings)
  auto const bf = material_step_mixture(ff[0].effects->par, l, mu, -1, frac, scattering);
  BOOST_REQUIRE(bf[0].effects);
  BOOST_CHECK(within_roundings(energy_of(bf[0].effects->par[QOP], mu), e0, 100.));
  BOOST_CHECK(within_roundings(bf[0].effects->energy_change, -ff[0].effects->energy_change, 100., e0));
  // Against the motion, the noise of z is var(Ein / z) = Ein^2 var(z) / z^4 on the energy Ec = Ein / z before the
  // continuous gain, carried to the output by dEout/dEc. That derivative is taken from the q/p row of the Jacobian of
  // the same step with var(z) = 0: F(q/p, q/p) = (Eout pin^3) / (Ein pout^3) dEout/dEc / z.
  auto const bz = material_step_mixture(ff[0].effects->par, l, mu, -1, {{1., z, 0.}}, scattering);
  BOOST_REQUIRE(bz[0].effects);
  double const ein     = e1;
  double const pin     = p1;
  double const eout    = energy_of(bz[0].effects->par[QOP], mu);
  double const pout    = std::sqrt(eout * eout - mu.mass * mu.mass);
  double const dout_dc = bz[0].effects->F(QOP, QOP) * z * ein * pout * pout * pout / (eout * pin * pin * pin);
  double const dq_out  = eout / (pout * pout * pout);
  double const z_term  = bf[0].effects->noise(QOP, QOP) - bz[0].effects->noise(QOP, QOP);
  // the difference of two noises that differ by about 10%: 1e3 roundings
  BOOST_CHECK(within_roundings(z_term, dq_out * dq_out * dout_dc * dout_dc * ein * ein * vz / (z * z * z * z), 1e3));
  BOOST_CHECK_EQUAL(bf[0].effects->energy_variance, bz[0].effects->energy_variance + (ein / z) * (ein / z) * vz);

  // Jacobian of the step with z against central finite differences, both directions, with the steps and the
  // criterion of jacobian_vs_finite_differences
  for (int sign : {+1, -1}) {
    auto const ref = material_step_mixture(par, l, mu, sign, frac, scattering);
    BOOST_REQUIRE(ref[0].effects);
    double const eps[s_dim] = {1e-3, 1e-3, 1e-6, 1e-6, 1e-9, 1e-3};
    for (unsigned int j = 0; j < s_dim; ++j) {
      vector_t up = par, dn = par;
      up[j] += eps[j];
      dn[j] -= eps[j];
      auto const ru = material_step_mixture(up, l, mu, sign, frac, scattering);
      auto const rd = material_step_mixture(dn, l, mu, sign, frac, scattering);
      BOOST_REQUIRE(ru[0].effects && rd[0].effects);
      for (unsigned int i = 0; i < s_dim; ++i) {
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
// convergence at the end of the range; an explicit failure, with no energy, when the maximum number of iterations is
// reached.
BOOST_AUTO_TEST_CASE(implicit_midpoint_iterations) {
  using sand::tracker::kalman::test::proton;
  sand::material_layer const l = graphite(0., 4.);
  double const len             = 4.;
  auto energy = [](double p, const particle_hypothesis& hyp) { return std::sqrt(p * p + hyp.mass * hyp.mass); };
  auto dedx   = [&](double e, const particle_hypothesis& hyp) {
    return ionisation_energy_loss(std::sqrt(e * e - hyp.mass * hyp.mass), hyp, l, len).rate;
  };
  // Typical cases: number of iterations, the same in both directions (deterministic: exact counts)
  struct typical {
    particle_hypothesis hyp;
    double p;
    int iterations;
  };
  for (auto const& c : {typical{mu, 1000., 3}, typical{mu, 300., 4}, typical{proton, 500., 7}}) {
    double const e0 = energy(c.p, c.hyp);
    for (int sign : {+1, -1}) {
      auto const r = implicit_midpoint_energy(e0, c.hyp, l, len, sign);
      BOOST_REQUIRE(r.status == midpoint_status::converged);
      BOOST_CHECK_EQUAL(r.iterations, c.iterations);
      // Converged: E1 = E0 - sign L dE/dx(Em) to the tolerance of the iteration, 1e-14 E0 (the last correction),
      // within a few roundings of E0
      double const em = 0.5 * (e0 + r.energy);
      BOOST_CHECK(std::abs(r.energy - (e0 - sign * len * dedx(em, c.hyp))) <= 1e-14 * e0 + 8. * s_eps * e0);
      // and it is the energy of the material step
      vector_t par;
      par[QOP]      = 1. / c.p;
      auto const fx = material_step_mixture(par, l, c.hyp, sign, {{1.}}, scattering);
      BOOST_REQUIRE(fx[0].effects);
      double const p = c.hyp.abs_charge / fx[0].effects->par[QOP];
      BOOST_CHECK(within_roundings(energy(p, c.hyp), r.energy, 100.));
    }
  }

  // A proton of 100 MeV/c (5.3 MeV of kinetic energy) at the end of its range, against the motion through 4 mm of
  // graphite: the explicit start overshoots (the contraction factor L |f'| / 2 is above 1 at the start), and the
  // iteration then converges slowly, with a contraction factor of about 0.56 at the solution. It converges, in 52
  // iterations, to the solution of the midpoint equation, and the material step gives that energy.
  double const e0 = energy(100., proton);
  double const h  = 1e-4 * (e0 - proton.mass);
  double const fp = (dedx(e0 + h, proton) - dedx(e0 - h, proton)) / (2. * h);
  BOOST_CHECK_GT(0.5 * len * std::abs(fp), 1.);
  auto const r = implicit_midpoint_energy(e0, proton, l, len, -1);
  BOOST_REQUIRE(r.status == midpoint_status::converged);
  BOOST_CHECK_EQUAL(r.iterations, 52);
  double const em  = 0.5 * (e0 + r.energy);
  double const hm  = 1e-4 * (em - proton.mass);
  double const fpm = (dedx(em + hm, proton) - dedx(em - hm, proton)) / (2. * hm);
  BOOST_CHECK_LT(0.5 * len * std::abs(fpm), 0.6);
  BOOST_CHECK(std::abs(r.energy - (e0 + len * dedx(em, proton))) <= 1e-14 * e0 + 8. * s_eps * e0);
  vector_t slow;
  slow[QOP]       = 1. / 100.;
  auto const back = material_step(slow, l, proton, -1, scattering);
  BOOST_REQUIRE(back);
  BOOST_CHECK(within_roundings(energy(proton.abs_charge / back->par[QOP], proton), r.energy, 100.));

  // The limit, forced with a lower maximum through the iteration itself: with 51 iterations the same case does not
  // converge, and the result says so (no energy); with 52 it converges to the same energy, bit for bit.
  auto const capped = sand::tracker::kalman::detail::midpoint_iteration(e0, proton, l, len, -1, 51);
  BOOST_CHECK(capped.status == midpoint_status::not_converged);
  BOOST_CHECK_EQUAL(capped.iterations, 51);
  BOOST_CHECK_EQUAL(capped.energy, 0.);
  auto const enough = sand::tracker::kalman::detail::midpoint_iteration(e0, proton, l, len, -1, 52);
  BOOST_REQUIRE(enough.status == midpoint_status::converged);
  BOOST_CHECK_EQUAL(enough.energy, r.energy);

  // Along the motion the same proton stops: status stopped, and no result from the material step
  BOOST_CHECK(implicit_midpoint_energy(e0, proton, l, len, +1).status == midpoint_status::stopped);
  BOOST_CHECK(!material_step(slow, l, proton, +1, scattering));
  // The hypothesis is checked as by the material step
  BOOST_CHECK_THROW(implicit_midpoint_energy(e0, particle_hypothesis{proton.mass, 0.}, l, len, -1),
                    std::invalid_argument);
}

// The material step rejects a model that is not a mixture.
BOOST_AUTO_TEST_CASE(material_step_mixture_checks_model) {
  sand::material_layer const l = graphite(0., 4.);
  vector_t par;
  par[QOP]          = -1. / 500.;
  double const qnan = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{0.}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{qnan}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0., 0.}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., qnan, 0.}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0.9, -0.01}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, mu, +1, {{1., 0.9, qnan}}, scattering), std::invalid_argument);
  BOOST_CHECK_THROW(material_step_mixture(par, l, particle_hypothesis{mu.mass, 0.}, +1, {{1.}}, scattering),
                    std::invalid_argument);
  // A straight track: every component unchanged, with its weight
  vector_t straight;
  auto const none = material_step_mixture(straight, l, mu, +1, {{0.25}, {0.75, 0.5, 0.1}}, scattering);
  BOOST_REQUIRE_EQUAL(none.size(), 2u);
  for (auto const& c : none) {
    BOOST_REQUIRE(c.effects);
    BOOST_CHECK_EQUAL(c.effects->par[QOP], 0.);
    BOOST_CHECK_EQUAL(c.effects->noise(QOP, QOP), 0.);
    BOOST_CHECK_EQUAL(c.effects->energy_change, 0.);
  }
}

// The mixtures hold up to max_energy_loss_components components, with no heap allocation: a full mixture goes through
// the step and the reduction, and one more component is an error.
BOOST_AUTO_TEST_CASE(mixture_capacity) {
  BOOST_CHECK_EQUAL(max_energy_loss_components, 6u);
  BOOST_CHECK_EQUAL(energy_loss_mixture::capacity(), max_energy_loss_components);
  BOOST_CHECK_EQUAL(sand::tracker::kalman::material_mixture::capacity(), max_energy_loss_components);
  sand::material_layer const l = graphite(0., 4.);
  vector_t par;
  par[QOP] = -1. / 500.;
  energy_loss_mixture full;
  for (std::size_t k = 0; k < max_energy_loss_components; ++k) {
    full.push_back({1. / max_energy_loss_components, 1. - 0.05 * k, 1e-3});
  }
  BOOST_CHECK_EQUAL(full.size(), max_energy_loss_components);
  auto const mix = material_step_mixture(par, l, mu, +1, full, scattering);
  BOOST_REQUIRE_EQUAL(mix.size(), max_energy_loss_components);
  for (auto const& c : mix) {
    BOOST_CHECK(c.effects);
  }
  BOOST_CHECK(reduce_material_mixture(mix));
  BOOST_CHECK_THROW(full.push_back({0.1}), std::length_error);
  BOOST_CHECK_EQUAL(full.size(), max_energy_loss_components);
  BOOST_CHECK_THROW((energy_loss_mixture{{0.1}, {0.1}, {0.1}, {0.1}, {0.1}, {0.1}, {0.1}}), std::length_error);
  material_effects const a = synthetic_effects(-1. / 500., 1.);
  BOOST_CHECK_THROW(
      (sand::tracker::kalman::material_mixture{{0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}, {0.1, a}}),
      std::length_error);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
