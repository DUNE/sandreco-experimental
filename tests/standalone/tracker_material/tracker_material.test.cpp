#define BOOST_TEST_MODULE tracker_material
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <material/material_model.hpp>
#include <material/material_table.hpp>
#include <tracker_material/station_layers.hpp>
#include <tracker_material/tracker_material.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

// The global sand::tracker::tracker_material on the test geometry.

using sand::tracker::tracker_material;
using sand::tracker::with_properties;

namespace {
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", sand::test::tracker_geoinfo_config()},
            {"sand::material_table", ufw::json::object()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  /// The tracker of the test geometry and the material table of the context
  const sand::geoinfo::tracker_info& tracker() { return context().instance<sand::geoinfo>().tracker(); }
  const sand::material_table& table() { return context().instance<sand::material_table>(); }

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

  std::vector<sand::material_layer> crossed(const sand::material_model& m, double z_from, double z_to, int direction) {
    return m.crossed_layers(sand::pos_3d(0., 0., z_from), sand::dir_3d(0., 0., direction), z_to);
  }

  /// All the layers: those crossed along the motion from far upstream to far downstream of the tracker
  std::vector<sand::material_layer> all_layers(const sand::material_model& m) { return crossed(m, -1e9, 1e9, +1); }

  /// The message of the configuration error of a job, empty if there is none
  std::string error_of(const char* cfg) {
    context();
    try {
      tracker_material const m{ufw::config(ufw::json::parse(cfg))};
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

  /// The material of the stations, made by the global
  const sand::material_model& stations() {
    static tracker_material const m{ufw::config((context(), ufw::json{{"type", "stations"}}))};
    return m.model();
  }
} // namespace

// The layers of "stations" are those of tracker_info, one for one, sorted by z, with the properties of the material
// table for their material name.
BOOST_AUTO_TEST_CASE(stations_have_the_layers_of_geoinfo) {
  auto const layers = all_layers(stations());
  BOOST_REQUIRE_GT(n_tracker_layers(), 0u);
  BOOST_CHECK_EQUAL(layers.size(), n_tracker_layers());
  BOOST_CHECK(std::is_sorted(layers.begin(), layers.end(),
                             [](const sand::material_layer& a, const sand::material_layer& c) { return a.z < c.z; }));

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
BOOST_AUTO_TEST_CASE(crossed_layers_of_the_stations) {
  auto const& b = stations();
  auto const L  = all_layers(b);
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

// "none" is a material without layers.
BOOST_AUTO_TEST_CASE(none) {
  context();
  tracker_material const m{ufw::config(ufw::json{{"type", "none"}})};
  BOOST_CHECK(all_layers(m.model()).empty());
  BOOST_CHECK_EQUAL(m.model().radiation_lengths(sand::pos_3d(0., 0., -1e9), sand::dir_3d(0., 0., 1.), 1e9), 0.);
}

BOOST_AUTO_TEST_CASE(wrong_configurations) {
  for (auto const* cfg : {R"({ "type" : "geometry" })", R"({ "type" : "Stations" })", R"({ "type" : 3 })"}) {
    BOOST_CHECK_MESSAGE(contains(error_of(cfg), R"('type' must be one of "stations", "none")"), error_of(cfg));
  }
  BOOST_CHECK_MESSAGE(contains(error_of(R"({ "type" : "none", "file" : "x" })"), "unknown key 'file'"), "file");
  BOOST_CHECK_MESSAGE(contains(error_of("{}"), "missing required key 'type'"), error_of("{}"));
}

// Construction errors: a material that is not in the table (named in the message), a layer without thickness, an X0
// different from that of the table.
BOOST_AUTO_TEST_CASE(layer_that_does_not_agree_with_the_table) {
  using layer              = sand::geoinfo::tracker_info::material_layer;
  double const x0_graphite = table().at("Graphite").radiation_length;
  BOOST_CHECK_NO_THROW(with_properties(layer{100., 104., "Graphite", x0_graphite}, table()));
  auto const error = [](const layer& l) {
    try {
      with_properties(l, table());
    } catch (const std::exception& e) {
      return std::string(e.what());
    }
    return std::string();
  };
  auto const unknown = error({200., 201., "Unobtainium", 10.});
  BOOST_CHECK_MESSAGE(contains(unknown, "Material 'Unobtainium'") && contains(unknown, "not in sand::material_table"),
                      "unexpected error: '" << unknown << "'");
  auto const flat = error({100., 100., "Graphite", x0_graphite});
  BOOST_CHECK_MESSAGE(contains(flat, "must be positive"), "unexpected error: '" << flat << "'");
  auto const other_x0 = error({100., 104., "Graphite", 1.001 * x0_graphite});
  BOOST_CHECK_MESSAGE(contains(other_x0, "do not describe the same geometry"),
                      "unexpected error: '" << other_x0 << "'");
}

FIX_TEST_EXIT
