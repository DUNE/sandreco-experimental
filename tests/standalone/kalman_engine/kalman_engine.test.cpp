#define BOOST_TEST_MODULE kalman_engine
#include <boost/test/included/unit_test.hpp>

#include <kalman/engine.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <kalman/session.hpp>
#include <kalman/station_material.hpp>
#include <kalman/track.hpp>
#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <magnetic_field/magnetic_field.hpp>
#include <material/material_budget.hpp>
#include <material/material_table.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <random>
#include <string>
#include <vector>

// The configuration of sand::tracker::kalman::engine: required and unknown keys, invalid values, the "field" key
// that moved to sand::geoinfo, the "material_model" key. These cases stop a job, so they are tested here, with a ufw
// context whose globals hold the geometry, a sand::geoinfo with a general uniform field and the sand::material_table of
// the geometry. Here too: station_material_budget on the tracker of the test geometry, and a fit with the material of
// the stations. The engine in a job (sessions, propagation, hypothesis_from_pdg(), the "none" material model) is
// tested in tests/framework/042_kalman_engine.json; sand::geoinfo without a field in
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
            {"sand::material_table", ufw::json::object()}}},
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

  /// Thickness of the track of the propagations outside a fit in stations_config(): not the recommended 0.62 of the
  /// test helpers, so that a value taken from elsewhere would be seen
  double constexpr propagation_thickness = 0.5;

  /// full_config() with the material of the stations
  ufw::config stations_config() {
    ufw::config cfg                                      = full_config();
    cfg["material_model"]["type"]                        = "stations";
    cfg["material_model"]["propagation_track_thickness"] = propagation_thickness;
    return cfg;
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
      {"material_model", "type", "material_model.type"},
      {"material_model", nullptr, "material_model"},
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

// The "material_model" key: an object with a known "type" and no other key. The message names the problem.
BOOST_AUTO_TEST_CASE(material_model_errors) {
  struct bad {
    ufw::json value;
    const char* expected;
  };
  bad const cases[] = {
      {ufw::json::parse(R"({ "type" : "geometry" })"), R"('material_model.type' must be "stations" or "none")"},
      {ufw::json::parse(R"({ "type" : "Stations" })"), R"('material_model.type' must be "stations" or "none")"},
      {ufw::json::parse(R"({ "type" : 3 })"), R"('material_model.type' must be "stations" or "none")"},
      {ufw::json::parse(R"({ "type" : "stations", "merge" : true })"),
       "Unknown key 'merge' in the material_model configuration"},
      {ufw::json::parse(R"({ "type" : "none", "file" : "x" })"),
       "Unknown key 'file' in the material_model configuration"},
      {ufw::json::parse(R"("stations")"), "The material_model configuration of sand::tracker::kalman::engine must be "
                                          "an object"},
      {ufw::json::parse(R"({})"), "missing required key 'material_model.type'"},
      // The thickness of the track of the propagations outside a fit: required and positive with "stations", unknown
      // with "none" (no material, no scattering)
      {ufw::json::parse(R"({ "type" : "stations" })"),
       "missing required key 'material_model.propagation_track_thickness'"},
      {ufw::json::parse(R"({ "type" : "stations", "propagation_track_thickness" : 0 })"),
       "'material_model.propagation_track_thickness' must be positive"},
      {ufw::json::parse(R"({ "type" : "stations", "propagation_track_thickness" : -0.62 })"),
       "'material_model.propagation_track_thickness' must be positive"},
      {ufw::json::parse(R"({ "type" : "stations", "propagation_track_thickness" : "0.62" })"),
       "'material_model.propagation_track_thickness' must be a number"},
      {ufw::json::parse(R"({ "type" : "stations", "propagation_track_thickness" : null })"),
       "'material_model.propagation_track_thickness' must be a number"},
      {ufw::json::parse(R"({ "type" : "none", "propagation_track_thickness" : 0.62 })"),
       "Unknown key 'propagation_track_thickness' in the material_model configuration"},
  };
  for (auto const& c : cases) {
    ufw::config cfg       = full_config();
    cfg["material_model"] = c.value;
    auto const what       = error_of(cfg);
    BOOST_CHECK_MESSAGE(contains(what, c.expected),
                        "material_model " << c.value.dump() << ": unexpected error '" << what << "'");
  }
}

// "none": the engine owns no material and its sessions have none. (That a session without material fits as with an
// empty sand::fixed_material_budget is checked in kalman_daf and in the framework test 042.)
BOOST_AUTO_TEST_CASE(material_model_none) {
  engine const kf(full_config());
  BOOST_CHECK(kf.material() == nullptr);
  BOOST_CHECK(!kf.propagation_scattering());
  auto s = kf.make_session();
  BOOST_REQUIRE(static_cast<bool>(s));
  BOOST_CHECK(!s.has_material());
  BOOST_CHECK_THROW(s.propagation_scattering(), std::logic_error);
}

namespace {
  /// The tracker of the test geometry and the material table of the context
  const sand::geoinfo::tracker_info& tracker() {
    context();
    return ufw::context::current()->instance<sand::geoinfo>().tracker();
  }
  const sand::material_table& table() {
    context();
    return ufw::context::current()->instance<sand::material_table>();
  }

  std::size_t n_tracker_layers() {
    std::size_t n = 0;
    for (auto const& st : tracker().stations()) {
      n += st->layers.size();
    }
    return n;
  }

  /// The z of the layers, in order
  std::vector<double> centres(const std::vector<sand::material_layer>& v) {
    std::vector<double> z;
    for (auto const& l : v) {
      z.push_back(l.z);
    }
    return z;
  }

  bool same_properties(const sand::material_properties& a, const sand::material_properties& b) {
    return a.name == b.name && a.density == b.density && a.radiation_length == b.radiation_length
        && a.z_over_a == b.z_over_a && a.mean_excitation == b.mean_excitation && a.sternheimer.a == b.sternheimer.a
        && a.sternheimer.k == b.sternheimer.k && a.sternheimer.x0 == b.sternheimer.x0
        && a.sternheimer.x1 == b.sternheimer.x1 && a.sternheimer.c_bar == b.sternheimer.c_bar
        && a.sternheimer.delta0 == b.sternheimer.delta0;
  }

  /// crossed_layers() of a budget without lookup state
  std::vector<sand::material_layer> crossed(const sand::material_budget& b, double z_from, double z_to, int direction) {
    return b.crossed_layers(nullptr, sand::pos_3d(0., 0., z_from), 0., 0., direction, z_to);
  }
} // namespace

// The layers of the budget are those of tracker_info, one for one, sorted by z, with the properties of the material
// table for their material name.
BOOST_AUTO_TEST_CASE(station_budget_layers) {
  station_material_budget const b(tracker(), table());
  auto const& layers = b.layers();
  BOOST_REQUIRE_GT(n_tracker_layers(), 0u);
  BOOST_CHECK_EQUAL(layers.size(), n_tracker_layers());
  BOOST_CHECK(std::is_sorted(layers.begin(), layers.end(),
                             [](const sand::material_layer& a, const sand::material_layer& c) { return a.z < c.z; }));
  BOOST_CHECK_EQUAL(b.description(), "stations (" + std::to_string(n_tracker_layers()) + " layers)");
  BOOST_CHECK(b.make_lookup_state() == nullptr);

  // Every tracker layer has its counterpart: same centre and thickness, properties of the table
  std::size_t checked = 0;
  for (auto const& st : tracker().stations()) {
    for (auto const& m : st->layers) {
      double const zc = 0.5 * (m.z_min + m.z_max);
      auto const it   = std::find_if(layers.begin(), layers.end(), [&](const sand::material_layer& l) {
        return l.z == zc && l.thickness == m.thickness() && l.material.name == m.material;
      });
      BOOST_REQUIRE_MESSAGE(it != layers.end(),
                            "no layer for '" << m.material << "' at z = [" << m.z_min << ", " << m.z_max << "] mm");
      BOOST_CHECK(same_properties(it->material, table().at(m.material)));
      BOOST_CHECK_EQUAL(it->material.radiation_length, m.radiation_length);
      ++checked;
    }
  }
  BOOST_CHECK_EQUAL(checked, layers.size());

  // A graphite target of the drift geometry (docs/geoinfo_tracker_materials.md): 4 mm, X0 191.5 mm
  auto const graphite = std::find_if(layers.begin(), layers.end(), [](const sand::material_layer& l) {
    return l.material.name == "Graphite" && std::abs(l.thickness - 4.) < 1e-9;
  });
  BOOST_REQUIRE(graphite != layers.end());
  BOOST_CHECK_CLOSE(graphite->material.radiation_length, 191.5, 0.1);
  BOOST_CHECK(graphite->material.sternheimer.enabled());
}

// crossed_layers: the layers between two planes, in the direction of travel; a layer whose slab contains an end of the
// interval is crossed if its centre is in the interval (half-open as layer_in_interval()); nothing between two points
// of the same gap.
BOOST_AUTO_TEST_CASE(station_budget_crossed_layers) {
  station_material_budget const b(tracker(), table());
  auto const& L = b.layers();
  BOOST_REQUIRE_GT(L.size(), 20u);
  // Two layers at least 1 mm thick, at a quarter and three quarters of the list
  auto thick_from = [&](std::size_t k) {
    while (k < L.size() && L[k].thickness < 1.) {
      ++k;
    }
    BOOST_REQUIRE(k < L.size());
    return k;
  };
  std::size_t const i = thick_from(L.size() / 4);
  std::size_t const j = thick_from(3 * L.size() / 4);
  BOOST_REQUIRE_LT(i, j);
  std::vector<double> expected;
  for (std::size_t k = i; k <= j; ++k) {
    expected.push_back(L[k].z);
  }
  std::vector<double> reversed(expected.rbegin(), expected.rend());

  // Both ends inside a layer, on the side that includes it: from before the centre of i to after the centre of j
  double const a = L[i].z - 0.25 * L[i].thickness;
  double const c = L[j].z + 0.25 * L[j].thickness;
  BOOST_CHECK(centres(crossed(b, a, c, +1)) == expected);
  BOOST_CHECK(centres(crossed(b, c, a, -1)) == reversed);
  // Both ends inside a layer, on the other side: i and j are not crossed
  double const a2 = L[i].z + 0.25 * L[i].thickness;
  double const c2 = L[j].z - 0.25 * L[j].thickness;
  std::vector<double> const inner(expected.begin() + 1, expected.end() - 1);
  BOOST_CHECK(centres(crossed(b, a2, c2, +1)) == inner);
  BOOST_CHECK(centres(crossed(b, c2, a2, -1)) == std::vector<double>(inner.rbegin(), inner.rend()));
  // Ends on the centres: the layer on the starting plane is excluded, that on the target plane included
  BOOST_CHECK(centres(crossed(b, L[i].z, L[j].z, +1)) == std::vector<double>(expected.begin() + 1, expected.end()));
  BOOST_CHECK(centres(crossed(b, L[j].z, L[i].z, -1)) == std::vector<double>(reversed.begin() + 1, reversed.end()));
  // The layers carry their thickness and properties
  auto const all = crossed(b, a, c, +1);
  for (std::size_t k = 0; k < all.size(); ++k) {
    BOOST_CHECK_EQUAL(all[k].thickness, L[i + k].thickness);
    BOOST_CHECK(same_properties(all[k].material, L[i + k].material));
  }

  // A gap between two stations: the largest distance between the slabs of two consecutive layers
  std::size_t g  = 0;
  double largest = 0.;
  for (std::size_t k = 0; k + 1 < L.size(); ++k) {
    double const gap = (L[k + 1].z - 0.5 * L[k + 1].thickness) - (L[k].z + 0.5 * L[k].thickness);
    if (gap > largest) {
      largest = gap;
      g       = k;
    }
  }
  BOOST_REQUIRE_GT(largest, 1.);
  double const g1 = L[g].z + 0.5 * L[g].thickness + 0.25 * largest;
  double const g2 = L[g].z + 0.5 * L[g].thickness + 0.75 * largest;
  BOOST_CHECK(crossed(b, g1, g2, +1).empty());
  BOOST_CHECK(crossed(b, g2, g1, -1).empty());
  BOOST_CHECK(crossed(b, g1, g1, +1).empty());
  // Outside the tracker
  BOOST_CHECK(crossed(b, L.front().z - 1000., L.front().z - 500., +1).empty());
  BOOST_CHECK(crossed(b, L.back().z + 500., L.back().z + 1000., +1).empty());
  // The whole tracker, both ways
  BOOST_CHECK_EQUAL(crossed(b, L.front().z - 1., L.back().z + 1., +1).size(), L.size());
  BOOST_CHECK_EQUAL(crossed(b, L.back().z + 1., L.front().z - 1., -1).size(), L.size());
}

// The binary search of station_material_budget gives the layers of the linear scan of sand::fixed_material_budget on
// the same layers, for random intervals in both directions (including a direction against the order of the planes,
// as in the smoother).
BOOST_AUTO_TEST_CASE(station_budget_matches_fixed_budget) {
  station_material_budget const b(tracker(), table());
  sand::fixed_material_budget const f(b.layers());
  double const lo = b.layers().front().z - 50., hi = b.layers().back().z + 50.;
  std::mt19937 rng(158);
  std::uniform_real_distribution<double> z(lo, hi);
  for (int k = 0; k < 2000; ++k) {
    double const from = z(rng), to = (k % 10 == 0) ? b.layers()[k % b.layers().size()].z : z(rng);
    for (int direction : {+1, -1}) {
      BOOST_CHECK(centres(crossed(b, from, to, direction)) == centres(crossed(f, from, to, direction)));
    }
  }
}

// Construction errors: a material that is not in the table (named in the message), a layer without thickness, an X0
// different from that of the table.
BOOST_AUTO_TEST_CASE(station_budget_errors) {
  using layer              = sand::geoinfo::tracker_info::material_layer;
  double const x0_graphite = table().at("Graphite").radiation_length;
  BOOST_CHECK_NO_THROW(station_material_budget(std::vector<layer>{{100., 104., "Graphite", x0_graphite}}, table()));
  auto const error = [](const std::vector<layer>& v) {
    try {
      station_material_budget const b(v, table());
    } catch (const std::exception& e) {
      return std::string(e.what());
    }
    return std::string();
  };
  auto const unknown = error({{100., 104., "Graphite", x0_graphite}, {200., 201., "Unobtainium", 10.}});
  BOOST_CHECK_MESSAGE(contains(unknown, "material 'Unobtainium'") && contains(unknown, "not in sand::material_table"),
                      "unexpected error: '" << unknown << "'");
  auto const flat = error({{100., 100., "Graphite", x0_graphite}});
  BOOST_CHECK_MESSAGE(contains(flat, "must be positive"), "unexpected error: '" << flat << "'");
  auto const other_x0 = error({{100., 104., "Graphite", 1.001 * x0_graphite}});
  BOOST_CHECK_MESSAGE(contains(other_x0, "do not describe the same geometry"),
                      "unexpected error: '" << other_x0 << "'");
}

// "stations": the engine owns a station_material_budget with all the layers of the tracker, and every session has a
// probe of it: session.propagate() is the free propagate() with a probe of the material of the engine.
BOOST_AUTO_TEST_CASE(material_model_stations) {
  engine const kf(stations_config());
  BOOST_REQUIRE(kf.material() != nullptr);
  BOOST_CHECK_EQUAL(kf.material()->description(), "stations (" + std::to_string(n_tracker_layers()) + " layers)");
  auto s = kf.make_session();
  BOOST_REQUIRE(s.has_material());
  // The configured thickness of the track, in the engine and in its sessions
  BOOST_REQUIRE(kf.propagation_scattering());
  BOOST_CHECK_EQUAL(kf.propagation_scattering()->track_thickness, propagation_thickness);
  BOOST_CHECK_EQUAL(s.propagation_scattering().track_thickness, propagation_thickness);

  auto const& L = dynamic_cast<const station_material_budget&>(*kf.material()).layers();
  sand::uniform_field const field(sand::dir_3d(bx, by, bz));
  sand::field_probe probe(field);
  sand::material_probe material(*kf.material());
  state in              = make_state();
  in.z                  = L.front().z - 10.;
  in.par[Y]             = -2384.73;
  double const z_end    = L.front().z + 1000.;
  auto const a          = s.propagate(in, z_end, mu);
  auto const b =
      propagate(in, z_end, mu, probe, material, scattering_context{propagation_thickness}, kf.propagator_settings());
  auto const field_only = propagate(in, z_end, mu, probe, kf.propagator_settings());
  BOOST_REQUIRE(a && b && field_only);
  for (unsigned int i = 0; i < s_dim; ++i) {
    BOOST_CHECK_EQUAL(a->out.par[i], b->out.par[i]);
    BOOST_CHECK_EQUAL(a->out.cov(i, i), b->out.cov(i, i));
  }
  // The configured value is the one used: another thickness gives another scattering noise (larger for a thicker
  // track, the logarithm growing), with the same parameters
  auto const thicker = propagate(in, z_end, mu, probe, material, scattering_context{2. * propagation_thickness},
                                 kf.propagator_settings());
  BOOST_REQUIRE(thicker);
  BOOST_CHECK_EQUAL(thicker->out.par[QOP], a->out.par[QOP]);
  BOOST_CHECK_GT(thicker->out.cov(TY, TY), a->out.cov(TY, TY));
  // The material is crossed: energy loss and scattering noise
  BOOST_CHECK_GT(std::abs(a->out.par[QOP]), std::abs(field_only->out.par[QOP]));
  BOOST_CHECK_GT(a->out.cov(TX, TX), field_only->out.cov(TX, TX));
}

// A fit through the material of the stations: a 1 GeV/c muon simulated with the session of a "stations" engine (mean
// energy loss at every layer, no scattering), crossing wire planes at the centre of the gas layers of the first metre
// of the tracker, in three views (0, -5 and +5 degrees), with exact TDC times and both sides of each wire as
// candidates. The fit with the same session must succeed.
BOOST_AUTO_TEST_CASE(fit_with_station_material) {
  engine const kf(stations_config());
  auto s        = kf.make_session();
  auto const& L = dynamic_cast<const station_material_budget&>(*kf.material()).layers();

  state truth;
  truth.z         = L.front().z - 10.;
  truth.direction = +1;
  truth.par[X]    = 30.;
  truth.par[Y]    = -2384.73;
  truth.par[TX]   = 0.05;
  truth.par[TY]   = -0.1;
  truth.par[QOP]  = -1. / 1000.;
  truth.par[T]    = 20.;

  track trk{mu, {}, {}};
  double const pi        = std::acos(-1.);
  double const angles[3] = {0., -5. * pi / 180., 5. * pi / 180.};
  state current          = truth;
  state first;
  for (auto const& l : L) {
    if (l.z > L.front().z + 1000.) {
      break;
    }
    if (l.material.name != "driftGas") {
      continue;
    }
    // The wire plane a little downstream of the gas layer centre, so that the layer is crossed before it
    double const z = l.z + 0.1;
    auto const r   = s.propagate(current, z, mu);
    BOOST_REQUIRE(r);
    current = r->out;
    if (trk.sites.empty()) {
      first = current;
    }
    double const ang = angles[trk.sites.size() % 3];
    double const ux = std::cos(ang), uy = std::sin(ang);
    double const across = -uy * current.par[X] + ux * current.par[Y];
    double const c      = 10. * std::round(across / 10.);
    double const x0 = -c * uy, y0 = c * ux;
    wire_geometry const w{{x0 - 2000. * ux, y0 - 2000. * uy, z}, {x0 + 2000. * ux, y0 + 2000. * uy, z}};
    double d, len;
    detail::wire_distance(current.par, w, d, len);
    double const tdc    = s.wire_time(current, w, d >= 0 ? +1 : -1).value;
    std::size_t const k = trk.sites.size();
    trk.sites.push_back({z, {{w, tdc, +1, 2u * k + 1u}, {w, tdc, -1, 2u * k}}});
  }
  BOOST_REQUIRE_GE(trk.sites.size(), 12u);

  state seed                = first;
  double const sigma[s_dim] = {1., 1., 0.01, 0.01, 1e-4, 2.};
  seed.cov                  = sym_matrix_t();
  for (unsigned int i = 0; i < s_dim; ++i) {
    seed.cov(i, i) = sigma[i] * sigma[i];
  }
  auto const outcome = s.fit(trk, seed);
  BOOST_CHECK_MESSAGE(outcome.ok(), "fit through the station material failed: " << outcome.reason);
  BOOST_TEST_MESSAGE("fit with the station material: "
                     << trk.sites.size() << " sites, " << trk.fit.iterations << " passes, chi2 " << trk.fit.chi2
                     << " for ndf " << trk.fit.ndf << ", thickness of the track " << trk.fit.track_thickness << " X0");

  // The fit computes its own thickness of the track, from the material of the stations between the seed and the last
  // site: positive, the one of track_thickness(), and not the configured value of the propagations
  sand::uniform_field const field(sand::dir_3d(bx, by, bz)); // the field of sand::geoinfo in context()
  sand::field_probe probe(field);
  sand::material_probe material(*kf.material());
  BOOST_CHECK_GT(trk.fit.track_thickness, 0.);
  BOOST_CHECK_EQUAL(trk.fit.track_thickness,
                    track_thickness(seed, trk.sites.back().z, mu, probe, material, kf.propagator_settings()));
  // An engine with another configured value fits the same track to the same result, bit for bit
  ufw::config other_cfg                                      = stations_config();
  other_cfg["material_model"]["propagation_track_thickness"] = 4. * propagation_thickness;
  engine const other(other_cfg);
  auto s2      = other.make_session();
  track trk2   = trk;
  auto const o = s2.fit(trk2, seed);
  BOOST_REQUIRE(outcome.ok() && o.ok());
  BOOST_CHECK_EQUAL(trk2.fit.track_thickness, trk.fit.track_thickness);
  for (std::size_t k = 0; k < trk.sites.size(); ++k) {
    for (unsigned int i = 0; i < s_dim; ++i) {
      BOOST_CHECK_EQUAL(trk2.fit.states[k].par[i], trk.fit.states[k].par[i]);
      BOOST_CHECK_EQUAL(trk2.fit.states[k].cov(i, i), trk.fit.states[k].cov(i, i));
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
