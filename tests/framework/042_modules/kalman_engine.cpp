#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/engine.hpp>
#include <tracker_kalman/material_step.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <geoinfo/geoinfo.hpp>
#include <tracker/state.h>
#include <kalman_engine/kalman/track.hpp>

#include <magnetic_field/uniform_field.hpp>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_material/tracker_material.hpp>
#include <particle_table/particle_table.hpp>

#include <ufw/config.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <deque>
#include <vector>

namespace sand::test {

  using namespace sand::tracker::kalman;
  using sand::tracker::state;

  /**
   * Check a Kalman fit in a job, with everything from the globals: the settings of sand::tracker::kalman::engine, the
   * field of sand::geoinfo (uniform, 0.6 T along x), the material of sand::tracker::tracker_material ("none"), the
   * constants of the wires of sand::tracker::tracker_calibration and the particles of sand::particle_table.
   *
   * The settings are those configured; the propagation is the analytic helix, with the numbers and tolerances of the
   * standalone tests of the formulas; a simple fit succeeds.
   *
   * The expected values are those of tests/framework/042_kalman_engine.json.
   *
   * Configuration: none.
   */
  class kalman_engine : public ufw::process {
   public:
    kalman_engine() : process({}, {}) {}
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    void check_settings();
    void check_propagation(const propagation_setup& setup, const sand::particle& mu);
    void check_fit(const fit_setup& setup, const sand::particle& mu);
  };

  namespace {
    /// The field of geoinfo in the configuration [T]
    double constexpr B = 0.6;

    /// p [MeV] = kappa * B [T] * R [mm], as in the propagator
    double constexpr kappa = CLHEP::c_light * CLHEP::tesla;

    /// Relative difference in percent, as BOOST_CHECK_CLOSE
    bool close(double a, double b, double percent) {
      return std::abs(a - b) <= percent / 100. * std::abs(a) && std::abs(a - b) <= percent / 100. * std::abs(b);
    }
  } // namespace

  void kalman_engine::configure(const ufw::config& cfg) { process::configure(cfg); }

  void kalman_engine::run() {
    check_settings();
    auto const& kf = instance<engine>();
    fit_setup const setup{
        {instance<sand::geoinfo>().field(), instance<sand::tracker::tracker_material>().model(), kf.max_step()},
        kf.daf_settings()};
    auto const& mu = instance<sand::particle_table>().at(13);
    check_propagation(setup.propagation, mu);
    check_fit(setup, mu);
    UFW_INFO("sand::tracker::kalman::engine: all checks passed.");
  }

  // The configured values
  void kalman_engine::check_settings() {
    auto const& kf = instance<engine>();
    UFW_ASSERT(kf.max_step() == 10., "largest step of the engine: {}", kf.max_step());
    auto const& d = kf.daf_settings();
    UFW_ASSERT(d.temperatures == std::vector<double>({81., 81., 9., 4., 1., 1.}) && d.chi2_cut == 9.
                   && d.max_iterations == 10 && d.convergence_threshold == 1e-3 && d.min_weight == 1e-3
                   && d.anneal_variance && d.initial_weights == daf_initial_weights::prediction
                   && d.final_prior_scale == 1e4,
               "DAF settings of the engine: {} temperatures, chi2 cut {}, max iterations {}, threshold {}, minimum "
               "weight {}, final prior scale {}",
               d.temperatures.size(), d.chi2_cut, d.max_iterations, d.convergence_threshold, d.min_weight,
               d.final_prior_scale);
  }

  void kalman_engine::check_propagation(const propagation_setup& setup, const sand::particle& mu) {
    // Helix in the field of geoinfo against the analytic solution, as helix_in_uniform_field in
    // tests/standalone/kalman/kalman_propagator.test.cpp: same numbers, same step (10 mm, the max_step of the engine
    // in the configuration) and same tolerances.
    double const p = 1000., z1 = 2000.;
    for (int q : {-1, +1}) {
      state s;
      s.par[state::QOP] = q / p;
      auto const res    = propagate_to_plane(s, z1, mu, 0., setup);
      UFW_ASSERT(res.has_value(), "helix propagation failed");
      double const R    = p / (kappa * std::abs(q) * B);
      double const root = std::sqrt(R * R - z1 * z1);
      double const y    = q * (R - root);
      double const ty   = q * z1 / root;
      double const sl   = R * std::asin(z1 / R);
      double const beta = p / std::sqrt(p * p + mu.mass * mu.mass);
      UFW_ASSERT(std::abs(res->state.par[state::X]) <= 1e-9, "helix: x = {}", res->state.par[state::X]);
      UFW_ASSERT(close(res->state.par[state::Y], y, 1e-6), "helix: y = {}, expected {}", res->state.par[state::Y], y);
      UFW_ASSERT(close(res->state.par[state::TY], ty, 1e-6), "helix: ty = {}, expected {}", res->state.par[state::TY],
                 ty);
      UFW_ASSERT(close(res->state.par[state::T], sl / (beta * CLHEP::c_light), 1e-6), "helix: t = {}, expected {}",
                 res->state.par[state::T], sl / (beta * CLHEP::c_light));
    }
  }

  // A simple fit: a 1 GeV/c muon crossing 12 planes of wires along x, 100 mm apart, without
  // material, with exact TDC times and both sides of each wire as candidates. The seed is the true state on the first
  // plane with a loose covariance. The fit must succeed, choose the true side where the track is not close to the
  // wire, and find the momentum. The wires have the constants of a wire of the geometry.
  void kalman_engine::check_fit(const fit_setup& setup, const sand::particle& mu) {
    auto const& tracker = instance<sand::geoinfo>().tracker();
    auto const& calibration =
        instance<sand::tracker::tracker_calibration>().at(*tracker.stations().front()->wires.front());
    std::deque<sand::geoinfo::tracker_info::wire> wires; // the candidates point to them
    state truth;
    truth.z                   = 100.;
    truth.par[state::X]              = 30.;
    truth.par[state::Y]              = 13.;
    truth.par[state::TX]             = 0.05;
    truth.par[state::TY]             = -0.1;
    truth.par[state::QOP]            = -1. / 1000.;
    truth.par[state::T]              = 20.;
    state seed                = truth;
    double const sigma[state::s_dim] = {1., 1., 0.01, 0.01, 1e-4, 2.};
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      seed.cov(i, i) = sigma[i] * sigma[i];
    }

    track trk{mu, {}, {}};
    std::vector<int> true_side;
    std::vector<double> drift;
    state current = truth;
    for (int k = 0; k < 12; ++k) {
      double const z = 100. + 100. * k;
      if (k > 0) {
        auto const r = propagate_to_plane(current, z, mu, 0., setup.propagation);
        UFW_ASSERT(r.has_value(), "propagation of the true track to z = {} failed", z);
        current = r->state;
      }
      double const yw = 10. * std::round(current.par[state::Y] / 10.);
      sand::geoinfo::tracker_info::wire w{};
      w.head = sand::pos_3d(-2000., yw, z);
      w.tail = sand::pos_3d(2000., yw, z);
      wires.push_back(w);
      double d, L;
      detail::wire_distance(current.par, w, d, L);
      int const side = d >= 0 ? +1 : -1;
      true_side.push_back(side);
      drift.push_back(std::abs(d));
      double const tdc = expected_tdc(current, w, side, calibration).value;
      trk.sites.push_back(
          {z, {{&wires.back(), calibration, tdc, +1, 2u * k + 1u}, {&wires.back(), calibration, tdc, -1, 2u * k}}});
    }

    auto const outcome = daf_fit(trk, seed, setup);
    UFW_ASSERT(outcome.ok(), "fit failed: {}", outcome.reason);
    UFW_ASSERT(trk.fit.states.size() == trk.sites.size() && trk.fit.weights.size() == trk.sites.size(),
               "fit result with {} states and {} weights for {} sites", trk.fit.states.size(), trk.fit.weights.size(),
               trk.sites.size());
    for (std::size_t k = 0; k < trk.sites.size(); ++k) {
      if (drift[k] > 0.5) {
        std::size_t const i = true_side[k] > 0 ? 0 : 1;
        UFW_ASSERT(trk.fit.weights[k][i] > 0.5, "site {}: weight of the true side {}, drift {} mm", k,
                   trk.fit.weights[k][i], drift[k]);
      }
    }
    auto const& first = trk.fit.states.front();
    double const pull = (first.par[state::QOP] - truth.par[state::QOP]) / std::sqrt(first.cov(state::QOP, state::QOP));
    UFW_ASSERT(std::abs(pull) < 3., "q/p on the first site: {}, true {}, pull {}", first.par[state::QOP],
               truth.par[state::QOP], pull);
    UFW_ASSERT(trk.fit.ndf > 0., "ndf {}", trk.fit.ndf);
    UFW_INFO("sand::tracker::kalman::engine: DAF fit: {} passes, chi2 {} for ndf {}, q/p pull {}.", trk.fit.iterations,
             trk.fit.chi2, trk.fit.ndf, pull);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::kalman_engine)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::kalman_engine)
