#define BOOST_TEST_MODULE kalman_engine
#include <boost/test/included/unit_test.hpp>

#include <kalman/engine.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <test_helpers.hpp>

#include <magnetic_field/magnetic_field.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <exception>
#include <string>
#include <vector>

// The configuration of sand::tracker::kalman::engine: required and unknown keys, invalid values, the "field" key
// that moved to sand::geoinfo. These cases stop a job, so they are tested here, with a ufw context whose globals hold
// the geometry and a sand::geoinfo with a general uniform field. The engine in a job (sessions, propagation,
// hypothesis_from_pdg()) is tested in tests/framework/042_kalman_engine.json; sand::geoinfo without a field in
// kalman_engine_no_field.test.cpp.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using namespace sand::tracker::kalman;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// Field of sand::geoinfo [T]: three components, so that each of them is checked
  double constexpr bx = 0.6, by = 0.05, bz = -0.02;

  /// The job context: geometry and geoinfo with a field, as globals. One for the whole test program.
  void context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager", {{"geometry", edep}}},
            {"sand::geoinfo", {{"field_model", {{"type", "uniform"}, {"value", ufw::json::array({bx, by, bz})}}}}}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
  }

  /// Muon hypothesis: the value does not matter here (see tests/standalone/kalman/kalman_test_helpers.hpp)
  particle_hypothesis const mu{105.6583755, 1.};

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

  ufw::config full_config() {
    context();
    return ufw::json::parse(R"({
      "calibration" : { "drift_velocity" : 0.04, "wire_velocity" : 180.0, "time_resolution" : 2.5, "t0_offset" : 12.0 },
      "propagator" : { "max_step" : 20.0, "max_slope" : 50.0 },
      "daf" : { "temperatures" : [50, 5, 1], "chi2_cut" : 12.0, "max_iterations" : 4, "convergence_threshold" : 0.01,
                "min_weight" : 0.0001, "anneal_variance" : false, "initial_weights" : "prediction",
                "final_prior_scale" : 100.0 },
      "material_model" : { "type" : "none" }
    })");
  }

  /// The message of the exception thrown by building an engine from cfg; empty if nothing is thrown
  std::string error_of(const ufw::config& cfg) {
    try {
      engine const kf(cfg);
    } catch (const std::exception& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }
} // namespace

BOOST_AUTO_TEST_SUITE(engine_tests)

// Every calibration, propagator and DAF key is required: removing any one of them, or a whole section, is an error
// that names the missing key.
BOOST_AUTO_TEST_CASE(missing_keys) {
  struct missing {
    const char* section;
    const char* key; // nullptr: the whole section is removed
    const char* name;
  };
  missing const cases[] = {
      {"calibration", "drift_velocity", "calibration.drift_velocity"},
      {"calibration", "wire_velocity", "calibration.wire_velocity"},
      {"calibration", "time_resolution", "calibration.time_resolution"},
      {"calibration", "t0_offset", "calibration.t0_offset"},
      {"propagator", "max_step", "propagator.max_step"},
      {"propagator", "max_slope", "propagator.max_slope"},
      {"daf", "temperatures", "daf.temperatures"},
      {"daf", "chi2_cut", "daf.chi2_cut"},
      {"daf", "max_iterations", "daf.max_iterations"},
      {"daf", "convergence_threshold", "daf.convergence_threshold"},
      {"daf", "min_weight", "daf.min_weight"},
      {"daf", "anneal_variance", "daf.anneal_variance"},
      {"daf", "initial_weights", "daf.initial_weights"},
      {"daf", "final_prior_scale", "daf.final_prior_scale"},
      {"calibration", nullptr, "calibration"},
      {"propagator", nullptr, "propagator"},
      {"daf", nullptr, "daf"},
  };
  // The full configuration is valid
  BOOST_CHECK_NO_THROW(engine{full_config()});
  for (auto const& c : cases) {
    ufw::config cfg = full_config();
    if (c.key) {
      cfg.at(c.section).erase(c.key);
    } else {
      cfg.erase(c.section);
    }
    bool thrown = false;
    try {
      engine const kf(cfg);
    } catch (const std::exception& e) {
      thrown = true;
      BOOST_CHECK_MESSAGE(std::string(e.what()).find("'" + std::string(c.name) + "'") != std::string::npos,
                          "the error for a missing '" << c.name << "' does not name it: " << e.what());
    }
    BOOST_CHECK_MESSAGE(thrown, "no error for a missing '" << c.name << "'");
  }
}

// The configured values, and the field of sand::geoinfo in the sessions: a session of the engine propagates as the
// free propagate() with a probe of the same field (all three components) and the settings of the engine.
BOOST_AUTO_TEST_CASE(configured_values) {
  engine const kf(full_config());
  BOOST_CHECK_EQUAL(kf.calibration().drift_velocity, 0.04);
  BOOST_CHECK_EQUAL(kf.calibration().wire_velocity, 180.);
  BOOST_CHECK_EQUAL(kf.calibration().time_resolution, 2.5);
  BOOST_CHECK_EQUAL(kf.calibration().t0_offset, 12.);
  BOOST_CHECK_EQUAL(kf.propagator_settings().max_step, 20.);
  BOOST_CHECK_EQUAL(kf.propagator_settings().max_slope, 50.);
  auto const& ds = kf.daf_settings();
  BOOST_CHECK(ds.temperatures == std::vector<double>({50., 5., 1.}));
  BOOST_CHECK_EQUAL(ds.chi2_cut, 12.);
  BOOST_CHECK_EQUAL(ds.max_iterations, 4);
  BOOST_CHECK_EQUAL(ds.convergence_threshold, 0.01);
  BOOST_CHECK_EQUAL(ds.min_weight, 1e-4);
  BOOST_CHECK(!ds.anneal_variance);
  BOOST_CHECK(ds.initial_weights == daf_initial_weights::prediction);
  BOOST_CHECK_EQUAL(ds.final_prior_scale, 100.);

  auto s = kf.make_session();
  BOOST_REQUIRE(static_cast<bool>(s));
  // The session has a copy of the DAF settings of the engine
  BOOST_CHECK(s.daf_settings().temperatures == ds.temperatures);
  BOOST_CHECK_EQUAL(s.daf_settings().chi2_cut, ds.chi2_cut);
  BOOST_CHECK_EQUAL(s.daf_settings().max_iterations, ds.max_iterations);
  BOOST_CHECK_EQUAL(s.daf_settings().convergence_threshold, ds.convergence_threshold);
  BOOST_CHECK_EQUAL(s.daf_settings().min_weight, ds.min_weight);
  BOOST_CHECK_EQUAL(s.daf_settings().anneal_variance, ds.anneal_variance);
  BOOST_CHECK(s.daf_settings().initial_weights == ds.initial_weights);
  BOOST_CHECK_EQUAL(s.daf_settings().final_prior_scale, ds.final_prior_scale);
  sand::uniform_field const field(sand::dir_3d(bx, by, bz));
  sand::field_probe probe(field);
  auto const in = make_state();
  auto const a  = s.propagate(in, 1500., mu);
  auto const b  = propagate(in, 1500., mu, probe, kf.propagator_settings());
  BOOST_REQUIRE(a && b);
  for (unsigned int i = 0; i < s_dim; ++i) {
    BOOST_CHECK_EQUAL(a->out.par[i], b->out.par[i]);
  }
  // Each component of the field matters: without it the result differs
  for (int k = 0; k < 3; ++k) {
    double c[3] = {bx, by, bz};
    c[k]        = 0.;
    sand::uniform_field const f(sand::dir_3d(c[0], c[1], c[2]));
    sand::field_probe pk(f);
    auto const r = propagate(in, 1500., mu, pk, kf.propagator_settings());
    BOOST_REQUIRE(r);
    BOOST_CHECK_MESSAGE(r->out.par[X] != a->out.par[X] || r->out.par[Y] != a->out.par[Y],
                        "component " << k << " of the field of sand::geoinfo is not used");
  }
}

BOOST_AUTO_TEST_CASE(invalid_configurations) {
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"({})")), std::exception);
  // The field is not a key of the engine any more, in any form
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"({ "field" : [0.6, 0.0] })")), std::exception);
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"({ "field" : 0.6 })")), std::exception);
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"({ "field" : [0.6, 0.0, 0.0] })")), std::exception);
  // Each of the following is the full configuration with one change
  auto with = [](const char* section, const char* key, const ufw::json& value) {
    ufw::config cfg = full_config();
    if (key) {
      cfg.at(section)[key] = value;
    } else {
      cfg[section] = value;
    }
    return cfg;
  };
  BOOST_CHECK_THROW(engine(with("fields", nullptr, 1)), std::exception);
  BOOST_CHECK_THROW(engine(with("calibration", "drift_vel", 1)), std::exception);
  // The old name of the time resolution is an unknown key, so a configuration that still uses it fails
  BOOST_CHECK_THROW(engine(with("calibration", "tdc_resolution", 3.5)), std::exception);
  BOOST_CHECK_THROW(engine(with("calibration", "drift_velocity", 0)), std::exception);
  BOOST_CHECK_THROW(engine(with("calibration", "wire_velocity", "fast")), std::exception);
  BOOST_CHECK_THROW(engine(with("calibration", "t0_offset", nullptr)), std::exception);
  BOOST_CHECK_THROW(engine(with("propagator", "max_step", -1)), std::exception);
  BOOST_CHECK_THROW(engine(with("propagator", nullptr, 3)), std::exception);
  // DAF settings: the section must be an object, with valid values
  BOOST_CHECK_THROW(engine(with("daf", nullptr, 3)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "temperatures", ufw::json::array())), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "temperatures", 4)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "temperatures", ufw::json::parse(R"([9, "1"])"))), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "temperatures", ufw::json::parse("[9, -1]"))), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "chi2_cut", 0)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "max_iterations", -1)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "max_iterations", 2.5)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "convergence_threshold", -0.1)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "min_weight", 1.0)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "min_weight", -0.1)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "anneal_variance", 1)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "initial_weights", "none")), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "initial_weights", 1)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "final_prior_scale", 0.5)), std::exception);
  BOOST_CHECK_THROW(engine(with("daf", "final_prior_scale", "big")), std::exception);
}

// An unknown key in the "daf" section is rejected and named, so that a misspelt key is not silently ignored.
BOOST_AUTO_TEST_CASE(daf_unknown_key) {
  for (auto const* key : {"temperature", "chi2cut", "field"}) {
    ufw::config cfg    = full_config();
    cfg.at("daf")[key] = 1;
    auto const what    = error_of(cfg);
    BOOST_CHECK_MESSAGE(contains(what, "Unknown key '" + std::string(key) + "' in the daf configuration"),
                        "unexpected error for '" << key << "': '" << what << "'");
  }
}

// A "field" key in the engine is an unknown key, whatever its value, and the message says where the field goes.
BOOST_AUTO_TEST_CASE(field_key_rejected) {
  for (auto const& value : {ufw::json::parse("[0.6, 0.0, 0.0]"),
                            ufw::json::parse(R"({ "type" : "uniform", "value" : [0.6, 0.0, 0.0] })")}) {
    ufw::config cfg = full_config();
    cfg["field"]    = value;
    auto const what = error_of(cfg);
    BOOST_CHECK_MESSAGE(contains(what, "Unknown key 'field'"), "unexpected error: '" << what << "'");
    BOOST_CHECK_MESSAGE(contains(what, R"("field_model" key of sand::geoinfo)"),
                        "the error does not point to the \"field_model\" key of sand::geoinfo: " << what);
  }
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
