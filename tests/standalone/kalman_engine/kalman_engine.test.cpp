#define BOOST_TEST_MODULE kalman_engine
#include <boost/test/included/unit_test.hpp>

#include <kalman_engine/engine.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/kalman/track.hpp>
#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <material/material_model.hpp>
#include <tracker_material/tracker_material.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <deque>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

// The configuration of sand::tracker::kalman::engine: required and unknown keys, invalid values. These cases stop a
// job, so they are tested here. Here too: a fit with the settings of the engine, the field of sand::geoinfo and the
// material of the stations, in a ufw context with those globals. The engine in a job is tested in
// tests/framework/042_kalman_engine.json.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using namespace sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// Field of sand::geoinfo [T]: three components, so that each of them is checked
  double constexpr bx = 0.6, by = 0.05, bz = -0.02;

  /// The job context: geometry, geoinfo with a field and the material table, as globals. One for the whole test
  /// program.
  void context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager", {{"geometry", edep}}},
            {"sand::geoinfo", {{"field_model", {{"type", "uniform"}, {"value", ufw::json::array({bx, by, bz})}}}}},
            {"sand::material_table", ufw::json::object()},
            {"sand::tracker::tracker_material", {{"type", "map"}}}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
  }

  /// Muon: the value of the mass does not matter here (see tests/standalone/kalman/kalman_test_helpers.hpp)
  sand::particle const mu{13, "mu-", 105.6583755, -1., "Lepton"};

  ufw::config full_config() {
    return ufw::json::parse(R"({
      "max_step" : 20.0,
      "daf" : { "temperatures" : [50, 5, 1], "chi2_cut" : 12.0, "max_iterations" : 4, "convergence_threshold" : 0.01,
                "min_weight" : 0.0001, "anneal_variance" : false, "initial_weights" : "prediction",
                "final_prior_scale" : 100.0 }
    })");
  }

  /// The message of the std::invalid_argument (the exception of a configuration error) thrown by building an engine
  /// from cfg; empty if nothing is thrown
  std::string error_of(const ufw::config& cfg) {
    try {
      engine const kf(cfg);
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }
} // namespace

BOOST_AUTO_TEST_SUITE(engine_tests)

// Every key is required: removing any one of them, or the whole block of the annealing filter, is a
// std::invalid_argument that names the engine and the missing key.
BOOST_AUTO_TEST_CASE(missing_keys) {
  BOOST_CHECK_NO_THROW(engine{full_config()});
  auto const check_missing = [](const ufw::config& cfg, const std::string& name) {
    auto const what = error_of(cfg);
    BOOST_CHECK_MESSAGE(contains(what, "sand::tracker::kalman::engine: missing required key '" + name + "'"),
                        "the error for a missing '" << name << "' does not name it: '" << what << "'");
  };
  for (std::string const key : {"max_step", "daf"}) {
    ufw::config cfg = full_config();
    cfg.erase(key);
    check_missing(cfg, key);
  }
  for (std::string const key : {"temperatures", "chi2_cut", "max_iterations", "convergence_threshold", "min_weight",
                                "anneal_variance", "initial_weights", "final_prior_scale"}) {
    ufw::config cfg = full_config();
    cfg.at("daf").erase(key);
    check_missing(cfg, "daf." + key);
  }
}

// The engine has the configured values.
BOOST_AUTO_TEST_CASE(configured_values) {
  engine const kf(full_config());
  BOOST_CHECK_EQUAL(kf.max_step(), 20.);
  auto const& ds = kf.daf_settings();
  BOOST_CHECK(ds.temperatures == std::vector<double>({50., 5., 1.}));
  BOOST_CHECK_EQUAL(ds.chi2_cut, 12.);
  BOOST_CHECK_EQUAL(ds.max_iterations, 4);
  BOOST_CHECK_EQUAL(ds.convergence_threshold, 0.01);
  BOOST_CHECK_EQUAL(ds.min_weight, 1e-4);
  BOOST_CHECK(!ds.anneal_variance);
  BOOST_CHECK(ds.initial_weights == daf_initial_weights::prediction);
  BOOST_CHECK_EQUAL(ds.final_prior_scale, 100.);
}

BOOST_AUTO_TEST_CASE(not_an_object) {
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"({})")), std::invalid_argument);
  BOOST_CHECK_THROW(engine(ufw::json::parse(R"([20.0])")), std::invalid_argument);
  ufw::config cfg = full_config();
  cfg["daf"]      = 3;
  BOOST_CHECK_THROW(engine{cfg}, std::invalid_argument);
}

// A value of the wrong type or out of its range, for each key: a std::invalid_argument that names the engine and the
// key. Integers are not converted: 2.5, true and 4294967297 (which ufw::json::get<int>() reads as 1) are rejected.
BOOST_AUTO_TEST_CASE(wrong_type_and_out_of_range) {
  struct bad {
    const char* key; ///< Dotted path
    ufw::json value;
  };
  bad const cases[] = {
      {"max_step", "50"},
      {"max_step", 0.},
      {"max_step", -1.},
      {"daf.temperatures", 9.},
      {"daf.temperatures", ufw::json::array()},
      {"daf.temperatures", ufw::json::parse("[9, 0]")},
      {"daf.temperatures", ufw::json::parse("[9, -1]")},
      {"daf.temperatures", ufw::json::parse(R"([9, "1"])")},
      {"daf.chi2_cut", "9"},
      {"daf.chi2_cut", 0.},
      {"daf.max_iterations", 2.5},
      {"daf.max_iterations", -1},
      {"daf.max_iterations", true},
      {"daf.max_iterations", 4294967297LL},
      {"daf.convergence_threshold", false},
      {"daf.convergence_threshold", 0.},
      {"daf.convergence_threshold", -0.1},
      {"daf.min_weight", "0"},
      {"daf.min_weight", 1.},
      {"daf.min_weight", -0.1},
      {"daf.anneal_variance", 1},
      {"daf.initial_weights", 1},
      {"daf.initial_weights", "none"},
      {"daf.final_prior_scale", "1e4"},
      {"daf.final_prior_scale", 0.5},
  };
  for (auto const& c : cases) {
    std::string const key = c.key;
    BOOST_TEST_CONTEXT(key << " = " << c.value.dump()) {
      ufw::config cfg = full_config();
      if (key.rfind("daf.", 0) == 0) {
        cfg.at("daf")[key.substr(4)] = c.value;
      } else {
        cfg[key] = c.value;
      }
      auto const what = error_of(cfg);
      BOOST_CHECK_MESSAGE(contains(what, "sand::tracker::kalman::engine: '" + key + "'"), "unexpected: " << what);
    }
  }
}

// An unknown key is rejected and named, so that a misspelt key is not silently ignored. Among them the keys of the
// field, the calibration and the material, which are globals of their own.
BOOST_AUTO_TEST_CASE(unknown_keys) {
  for (std::string const key : {"max_steps", "propagator", "calibration", "material_model", "field"}) {
    ufw::config cfg = full_config();
    cfg[key]        = ufw::json::object();
    BOOST_CHECK_MESSAGE(contains(error_of(cfg), "sand::tracker::kalman::engine: unknown key '" + key + "'"),
                        "unexpected error for '" << key << "': '" << error_of(cfg) << "'");
  }
  for (std::string const key : {"temperature", "chi2cut", "field"}) {
    ufw::config cfg    = full_config();
    cfg.at("daf")[key] = 1;
    BOOST_CHECK_MESSAGE(
        contains(error_of(cfg), "sand::tracker::kalman::engine, block 'daf': unknown key '" + key + "'"),
        "unexpected error for '" << key << "': '" << error_of(cfg) << "'");
  }
}

namespace {
  const sand::material_model& material() {
    context();
    return ufw::context::current()->instance<sand::tracker::tracker_material>().model();
  }

  /// All the layers of the tracker, by increasing z
  std::vector<sand::material_layer> all_layers() {
    return material().crossed_layers(sand::pos_3d(0., 0., -1e9), sand::dir_3d(0., 0., 1.), 1e9);
  }
} // namespace

// A fit through the material of the stations: a 1 GeV/c muon propagated through it (mean energy
// loss at every layer, no scattering), crossing wire planes at the centre of the gas layers of the first metre
// of the tracker, in three views (0, -5 and +5 degrees), with exact TDC times and both sides of each wire as
// candidates. The fit with the settings of the engine must succeed.
BOOST_AUTO_TEST_CASE(fit_with_station_material) {
  engine const kf(full_config());
  auto const layers = all_layers();
  sand::tracker::wire_calibration const calibration{0.05, 200., 3.5, 12.};
  fit_setup const setup{{ufw::context::current()->instance<sand::geoinfo>().field(), material(), kf.max_step()},
                        kf.daf_settings()};

  state truth;
  truth.z               = layers.front().z - 10.;
  truth.motion          = z_direction::downstream;
  truth.par[state::X]   = 30.;
  truth.par[state::Y]   = -2384.73;
  truth.par[state::TX]  = 0.05;
  truth.par[state::TY]  = -0.1;
  truth.par[state::QOP] = -1. / 1000.;
  truth.par[state::T]   = 20.;

  track trk{mu, {}, {}};
  std::deque<sand::geoinfo::tracker_info::wire> wires; // the candidates point to them
  double const pi        = std::acos(-1.);
  double const angles[3] = {0., -5. * pi / 180., 5. * pi / 180.};
  state current          = truth;
  state first;
  for (auto const& l : layers) {
    if (l.z > layers.front().z + 1000.) {
      break;
    }
    if (l.material.name != "driftGas") {
      continue;
    }
    // The wire plane a little downstream of the gas layer centre, so that the layer is crossed before it
    double const z = l.z + 0.1;
    double const radiation_lengths = material().radiation_lengths(current.position(), current.direction(), z);
    auto const r                   = propagate_to_plane(current, z, mu, radiation_lengths, setup.propagation);
    BOOST_REQUIRE(r);
    current = r->state;
    if (trk.sites.empty()) {
      first = current;
    }
    double const ang = angles[trk.sites.size() % 3];
    double const ux = std::cos(ang), uy = std::sin(ang);
    double const across = -uy * current.par[state::X] + ux * current.par[state::Y];
    double const c      = 10. * std::round(across / 10.);
    double const x0 = -c * uy, y0 = c * ux;
    sand::geoinfo::tracker_info::wire w{};
    w.head = sand::pos_3d(x0 - 2000. * ux, y0 - 2000. * uy, z);
    w.tail = sand::pos_3d(x0 + 2000. * ux, y0 + 2000. * uy, z);
    wires.push_back(w);
    double d, len;
    detail::wire_distance(current.par, w, d, len);
    double const tdc    = expected_tdc(current, w, d >= 0 ? +1 : -1, calibration).value;
    std::size_t const k = trk.sites.size();
    trk.sites.push_back(
        {z, {{&wires.back(), calibration, tdc, +1, 2u * k + 1u}, {&wires.back(), calibration, tdc, -1, 2u * k}}});
  }
  BOOST_REQUIRE_GE(trk.sites.size(), 12u);

  state seed                = first;
  double const sigma[state::s_dim] = {1., 1., 0.01, 0.01, 1e-4, 2.};
  seed.cov                         = state::sym_matrix_t();
  for (unsigned int i = 0; i < state::s_dim; ++i) {
    seed.cov(i, i) = sigma[i] * sigma[i];
  }
  auto const outcome = daf_fit(trk, seed, setup);
  BOOST_CHECK_MESSAGE(outcome.ok(), "fit through the station material failed: " << outcome.reason);
  BOOST_TEST_MESSAGE("fit with the station material: " << trk.sites.size() << " sites, " << trk.fit.iterations
                                                       << " passes, chi2 " << trk.fit.chi2 << " for ndf "
                                                       << trk.fit.ndf);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
