#include <kalman/daf.hpp>
#include <kalman_engine/engine.hpp>
#include <kalman_bridge/hypothesis.hpp>
#include <kalman/material.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

#include <magnetic_field/magnetic_field.hpp>
#include <material/material_budget.hpp>
#include <particle_table/particle_table.hpp>

#include <ufw/config.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sand::test {

  using namespace sand::tracker::kalman;

  /**
   * Check the Kalman engine in a job: sand::tracker::kalman::engine built from the globals, with the field of
   * sand::geoinfo (uniform, 0.6 T along x) and the particle hypotheses from sand::particle_table with the light nuclei.
   *
   * The session is a member, made at the first event and kept across the events of the job, as a reconstruction
   * module keeps it. The checks are those of the standalone tests of the core with the same numbers and tolerances:
   * the session against the free functions with a probe of the same field, the analytic helix, the settings and the
   * calibration of the engine, and hypothesis_from_pdg(). The DAF settings of the engine reach the session, and a
   * simple fit with session::fit() succeeds. The engine has the "none" material model: no material in the engine nor
   * in the session, and session::fit() without a material probe gives the same result, bit for bit, as with an empty
   * sand::fixed_material_budget passed by hand.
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
    void check_engine_settings(const engine& kf) const;
    void check_propagation(const particle_hypothesis& mu);
    void check_settings_used(const particle_hypothesis& mu);
    void check_wire_time();
    void check_hypotheses(const sand::particle_table& table) const;
    void check_fit(const particle_hypothesis& mu);

    session m_kf; ///< Unbound until the first event, kept across events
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

    /// Whether f throws std::invalid_argument
    template <typename F>
    bool throws_invalid_argument(F&& f) {
      try {
        f();
      } catch (const std::invalid_argument&) {
        return true;
      }
      return false;
    }
  } // namespace

  void kalman_engine::configure(const ufw::config& cfg) { process::configure(cfg); }

  void kalman_engine::run() {
    auto const& kf = instance<engine>();
    if (!m_kf) {
      m_kf = kf.make_session();
    }
    UFW_ASSERT(static_cast<bool>(m_kf), "make_session() gave an unbound session");
    UFW_ASSERT(kf.material() == nullptr, "the engine has a material with the \"none\" material model: {}",
               kf.material() ? kf.material()->description() : "");
    UFW_ASSERT(!m_kf.has_material(), "a session of an engine without material has a material");
    // A second session from the same engine is bound too, and independent of the first
    {
      session other = kf.make_session();
      UFW_ASSERT(static_cast<bool>(other), "a second session is unbound");
      session moved = std::move(other);
      UFW_ASSERT(static_cast<bool>(moved) && !other, "a moved session is not left unbound");
    }
    check_engine_settings(kf);

    auto const& table = instance<sand::particle_table>();
    check_hypotheses(table);
    auto const mu = hypothesis_from_pdg(table, 13);
    check_propagation(mu);
    check_settings_used(mu);
    check_wire_time();
    check_fit(mu);
    UFW_INFO("sand::tracker::kalman::engine: all checks passed.");
  }

  // The configured values, in the engine and in the copies held by the session
  void kalman_engine::check_engine_settings(const engine& kf) const {
    auto const& c = kf.calibration();
    auto const& p = kf.propagator_settings();
    UFW_ASSERT(c.drift.velocity == 0.04 && c.wire_velocity == 180. && c.time_resolution == 2.5 && c.t0_offset == 12.,
               "calibration of the engine: {} {} {} {}", c.drift.velocity, c.wire_velocity, c.time_resolution,
               c.t0_offset);
    UFW_ASSERT(p.max_step == 10. && p.max_slope == 50., "propagator settings of the engine: {} {}", p.max_step,
               p.max_slope);
    auto const& sc = m_kf.calibration();
    auto const& sp = m_kf.propagator_settings();
    UFW_ASSERT(sc.drift.velocity == c.drift.velocity && sc.wire_velocity == c.wire_velocity
                   && sc.time_resolution == c.time_resolution && sc.t0_offset == c.t0_offset,
               "the calibration of the session differs from the one of the engine");
    UFW_ASSERT(sp.max_step == p.max_step && sp.max_slope == p.max_slope,
               "the propagator settings of the session differ from the ones of the engine");

    // The DAF settings: the configured values in the engine, and the same values in the session
    auto const& d = kf.daf_settings();
    UFW_ASSERT(d.temperatures == std::vector<double>({81., 81., 9., 4., 1., 1.}) && d.chi2_cut == 9.
                   && d.max_iterations == 10 && d.convergence_threshold == 1e-3 && d.min_weight == 1e-3
                   && d.anneal_variance && d.initial_weights == daf_initial_weights::prediction
                   && d.final_prior_scale == 1e4,
               "DAF settings of the engine: {} temperatures, chi2 cut {}, max iterations {}, threshold {}, minimum "
               "weight {}, final prior scale {}",
               d.temperatures.size(), d.chi2_cut, d.max_iterations, d.convergence_threshold, d.min_weight,
               d.final_prior_scale);
    auto const& sd = m_kf.daf_settings();
    UFW_ASSERT(sd.temperatures == d.temperatures && sd.chi2_cut == d.chi2_cut && sd.max_iterations == d.max_iterations
                   && sd.convergence_threshold == d.convergence_threshold && sd.min_weight == d.min_weight
                   && sd.anneal_variance == d.anneal_variance && sd.initial_weights == d.initial_weights
                   && sd.final_prior_scale == d.final_prior_scale,
               "the DAF settings of the session differ from the ones of the engine");
  }

  void kalman_engine::check_propagation(const particle_hypothesis& mu) {
    // The session must be the free propagate() with a probe of the same field and the settings of the engine: same
    // code, so identical results. The field of geoinfo is the only field of the session.
    sand::uniform_field const bf(dir_3d(B, 0., 0.));
    sand::field_probe probe(bf);
    propagator_config const pc{10., 50.};
    auto const in = make_state();
    for (double z : {1500., -800.}) {
      auto const a = m_kf.propagate(in, z, mu);
      auto const b = propagate(in, z, mu, probe, pc);
      UFW_ASSERT(a && b, "propagation to z = {} failed", z);
      UFW_ASSERT(a->out.z == b->out.z && a->out.direction == b->out.direction && a->path_length == b->path_length,
                 "session and free propagate() differ at z = {}", z);
      for (unsigned int i = 0; i < s_dim; ++i) {
        UFW_ASSERT(a->out.par[i] == b->out.par[i], "par[{}] differs at z = {}", i, z);
        for (unsigned int j = 0; j < s_dim; ++j) {
          UFW_ASSERT(a->F(i, j) == b->F(i, j), "F({}, {}) differs at z = {}", i, j, z);
          UFW_ASSERT(a->out.cov(i, j) == b->out.cov(i, j), "cov({}, {}) differs at z = {}", i, j, z);
        }
      }
    }

    // Helix in the field of geoinfo against the analytic solution, as helix_in_uniform_field in
    // tests/standalone/kalman/kalman_propagator.test.cpp: same numbers, same step (10 mm, the max_step of the engine
    // in the configuration) and same tolerances.
    double const p = 1000., z1 = 2000.;
    for (int q : {-1, +1}) {
      state s;
      s.par[QOP]     = q / p;
      auto const res = m_kf.propagate(s, z1, mu);
      UFW_ASSERT(res.has_value(), "helix propagation failed");
      double const R    = p / (kappa * std::abs(q) * B);
      double const root = std::sqrt(R * R - z1 * z1);
      double const y    = q * (R - root);
      double const ty   = q * z1 / root;
      double const sl   = R * std::asin(z1 / R);
      double const beta = p / std::sqrt(p * p + mu.mass * mu.mass);
      UFW_ASSERT(std::abs(res->out.par[X]) <= 1e-9, "helix: x = {}", res->out.par[X]);
      UFW_ASSERT(close(res->out.par[Y], y, 1e-6), "helix: y = {}, expected {}", res->out.par[Y], y);
      UFW_ASSERT(close(res->out.par[TY], ty, 1e-6), "helix: ty = {}, expected {}", res->out.par[TY], ty);
      UFW_ASSERT(close(res->out.par[T], sl / (beta * CLHEP::c_light), 1e-6), "helix: t = {}, expected {}",
                 res->out.par[T], sl / (beta * CLHEP::c_light));
      UFW_ASSERT(close(res->path_length, sl, 1e-4), "helix: path length {}, expected {}", res->path_length, sl);
    }
  }

  // The settings of the engine are used by the session
  void kalman_engine::check_settings_used(const particle_hypothesis& mu) {
    sand::uniform_field const bf(dir_3d(B, 0., 0.));
    sand::field_probe probe(bf);
    auto const in = make_state();
    // With a coarser step the result differs (Runge-Kutta truncation)
    auto const coarse = propagate(in, 1500., mu, probe, {200., 50.});
    auto const fine   = m_kf.propagate(in, 1500., mu);
    UFW_ASSERT(coarse && fine, "propagation failed");
    UFW_ASSERT(coarse->out.par[Y] != fine->out.par[Y], "the step of the engine is not used");
    // and max_slope too: a straight track (q/p = 0) with ty = 60 keeps its slope, so it propagates with a limit of
    // 1000 but not with the one of the engine (50).
    state steep    = make_state();
    steep.par[TY]  = 60.;
    steep.par[QOP] = 0.;
    UFW_ASSERT(!m_kf.propagate(steep, 10., mu), "the max_slope of the engine is not used");
    UFW_ASSERT(propagate(steep, 10., mu, probe, {10., 1e3}).has_value(), "a straight steep track fails with 1000");
  }

  // The session's wire_time must be the free wire_time with the calibration of the engine
  void kalman_engine::check_wire_time() {
    auto s = make_state();
    s.z    = 500.;
    wire_geometry const w{{-2000., -15., 500.}, {2000., -15., 500.}};
    for (int side : {+1, -1}) {
      auto const a = m_kf.wire_time(s, w, side);
      auto const b = wire_time(s, w, side, m_kf.calibration());
      UFW_ASSERT(a.value == b.value, "wire_time differs for side {}", side);
      for (unsigned int i = 0; i < s_dim; ++i) {
        UFW_ASSERT(a.H[i] == b.H[i], "H[{}] of wire_time differs for side {}", i, side);
      }
    }
    // the configured offset enters the prediction
    reco_calibration no_offset = m_kf.calibration();
    no_offset.t0_offset        = 0.;
    double const d             = m_kf.wire_time(s, w, +1).value - wire_time(s, w, +1, no_offset).value;
    UFW_ASSERT(close(d, 12., 1e-9), "the t0 offset of the engine is not used: {}", d);
  }

  // A simple fit through the session: a 1 GeV/c muon crossing 12 planes of wires along x, 100 mm apart, without
  // material, with exact TDC times and both sides of each wire as candidates. The seed is the true state on the first
  // plane with a loose covariance. The fit must succeed, choose the true side where the track is not close to the
  // wire, and find the momentum. The session has no material ("none"): the fit is the same, bit for bit, as with an
  // empty material budget passed by hand.
  void kalman_engine::check_fit(const particle_hypothesis& mu) {
    state truth;
    truth.z                   = 100.;
    truth.par[X]              = 30.;
    truth.par[Y]              = 13.;
    truth.par[TX]             = 0.05;
    truth.par[TY]             = -0.1;
    truth.par[QOP]            = -1. / 1000.;
    truth.par[T]              = 20.;
    state seed                = truth;
    double const sigma[s_dim] = {1., 1., 0.01, 0.01, 1e-4, 2.};
    for (unsigned int i = 0; i < s_dim; ++i) {
      seed.cov(i, i) = sigma[i] * sigma[i];
    }

    track trk{mu, {}, {}};
    std::vector<int> true_side;
    std::vector<double> drift;
    state current = truth;
    for (int k = 0; k < 12; ++k) {
      double const z = 100. + 100. * k;
      if (k > 0) {
        auto const r = m_kf.propagate(current, z, mu);
        UFW_ASSERT(r.has_value(), "propagation of the true track to z = {} failed", z);
        current = r->out;
      }
      double const yw = 10. * std::round(current.par[Y] / 10.);
      wire_geometry const w{{-2000., yw, z}, {2000., yw, z}};
      double d, L;
      detail::wire_distance(current.par, w, d, L);
      int const side = d >= 0 ? +1 : -1;
      true_side.push_back(side);
      drift.push_back(std::abs(d));
      double const tdc = m_kf.wire_time(current, w, side).value;
      trk.sites.push_back({z, {{w, tdc, +1, 2u * k + 1u}, {w, tdc, -1, 2u * k}}});
    }

    track by_hand      = trk;
    auto const outcome = m_kf.fit(trk, seed);
    UFW_ASSERT(outcome.ok(), "fit through the session failed: {}", outcome.reason);
    sand::fixed_material_budget const no_material({});
    sand::material_probe no_material_probe(no_material);
    auto const outcome_by_hand = m_kf.fit(by_hand, seed, no_material_probe);
    UFW_ASSERT(outcome_by_hand.ok(), "fit with an empty material budget failed: {}", outcome_by_hand.reason);
    UFW_ASSERT(trk.fit.chi2 == by_hand.fit.chi2 && trk.fit.ndf == by_hand.fit.ndf
                   && trk.fit.iterations == by_hand.fit.iterations && trk.fit.weights == by_hand.fit.weights,
               "fit without material: chi2 {} ndf {}, with an empty budget: chi2 {} ndf {}", trk.fit.chi2, trk.fit.ndf,
               by_hand.fit.chi2, by_hand.fit.ndf);
    for (std::size_t k = 0; k < trk.fit.states.size(); ++k) {
      for (unsigned int i = 0; i < s_dim; ++i) {
        UFW_ASSERT(trk.fit.states[k].par[i] == by_hand.fit.states[k].par[i], "site {}, parameter {}: {} and {}", k, i,
                   trk.fit.states[k].par[i], by_hand.fit.states[k].par[i]);
        for (unsigned int j = 0; j < s_dim; ++j) {
          UFW_ASSERT(trk.fit.states[k].cov(i, j) == by_hand.fit.states[k].cov(i, j),
                     "site {}, covariance ({}, {}) differs", k, i, j);
        }
      }
    }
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
    double const pull = (first.par[QOP] - truth.par[QOP]) / std::sqrt(first.cov(QOP, QOP));
    UFW_ASSERT(std::abs(pull) < 3., "q/p on the first site: {}, true {}, pull {}", first.par[QOP], truth.par[QOP],
               pull);
    UFW_ASSERT(trk.fit.ndf > 0., "ndf {}", trk.fit.ndf);
    UFW_INFO("sand::tracker::kalman::engine: DAF fit through the session: {} passes, chi2 {} for ndf {}, q/p pull {}.",
             trk.fit.iterations, trk.fit.chi2, trk.fit.ndf, pull);
  }

  // Masses and charges from the particle table of the job, with the light nuclei of the extra table
  void kalman_engine::check_hypotheses(const sand::particle_table& table) const {
    auto const h_mu = hypothesis_from_pdg(table, 13);
    UFW_ASSERT(h_mu.mass == table.mass(13), "muon mass {}, table {}", h_mu.mass, table.mass(13));
    UFW_ASSERT(hypothesis_from_pdg(table, -13).mass == table.mass(13), "mu+ mass");
    UFW_ASSERT(std::abs(h_mu.mass - 105.6584) < 1e-9, "muon mass {} MeV, expected ROOT's 105.6584 MeV", h_mu.mass);
    UFW_ASSERT(hypothesis_from_pdg(table, 2212).mass > hypothesis_from_pdg(table, 211).mass, "m_p > m_pi");
    UFW_ASSERT(hypothesis_from_pdg(table, 211).mass > hypothesis_from_pdg(table, 13).mass, "m_pi > m_mu");
    for (int pdg : {13, -13, 211, -211, 321, -321, 2212, -2212}) {
      auto const h = hypothesis_from_pdg(table, pdg);
      UFW_ASSERT(h.abs_charge == 1., "|q| of {} is {}", pdg, h.abs_charge);
      UFW_ASSERT(h.mass == table.mass(pdg), "mass of {}: {}, table {}", pdg, h.mass, table.mass(pdg));
      UFW_ASSERT(h.mass >= s_min_heavy_particle_mass, "mass of {}: {} MeV, below the threshold of the material model",
                 pdg, h.mass);
    }
    // The light nuclei of the extra table: unchanged, with their charge
    for (auto const [pdg, charge] :
         {std::pair{1000010020, 1.}, std::pair{1000010030, 1.}, std::pair{1000020030, 2.}, std::pair{1000020040, 2.}}) {
      auto const h = hypothesis_from_pdg(table, pdg);
      UFW_ASSERT(h.abs_charge == charge, "|q| of {} is {}", pdg, h.abs_charge);
      UFW_ASSERT(h.mass == table.mass(pdg), "mass of {}: {}, table {}", pdg, h.mass, table.mass(pdg));
    }
    // The alpha, from the extra table: CODATA 2022 alpha particle mass energy equivalent
    auto const alpha = hypothesis_from_pdg(table, 1000020040);
    UFW_ASSERT(alpha.abs_charge == 2., "|q| of the alpha is {}", alpha.abs_charge);
    UFW_ASSERT(close(alpha.mass, 3727.3794118, 1e-12), "alpha mass {} MeV", alpha.mass);
    // Electrons and positrons are in the table but rejected until their energy-loss model exists (issue 174)
    for (int pdg : {11, -11}) {
      UFW_ASSERT(table.contains(pdg), "{} is not in the particle table", pdg);
      std::string message;
      try {
        hypothesis_from_pdg(table, pdg);
      } catch (const std::invalid_argument& e) {
        message = e.what();
      }
      UFW_ASSERT(message.find("electron energy-loss model is not implemented yet (issue 174)") != std::string::npos,
                 "PDG code {} not rejected with the message of issue 174: \"{}\"", pdg, message);
    }
    // An unknown code, and neutral particles, which cannot be fitted
    UFW_ASSERT(throws_invalid_argument([&] { hypothesis_from_pdg(table, 999999); }), "no error for an unknown code");
    for (int pdg : {22, 2112, 111, 14}) {
      UFW_ASSERT(throws_invalid_argument([&] { hypothesis_from_pdg(table, pdg); }), "no error for neutral {}", pdg);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::kalman_engine)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::kalman_engine)
