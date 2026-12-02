#define BOOST_TEST_MODULE material_types
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <material/material_budget.hpp>
#include <material/material_properties.hpp>

#include <ufw/utils.hpp>

#include <memory>
#include <string>
#include <utility>
#include <vector>

// The material types alone, without geometry: the interval convention, sand::fixed_material_budget, sand::material_probe
// (bound, unbound, moved) and a budget with lookup state. sand::material_table is tested in material_table.test.cpp.

using sand::pos_3d;

namespace {

  /// A layer of a made-up material centred at z (only z matters for the budget).
  sand::material_layer layer_at(double z) { return {z, 4., {"test", 1., 100., 0.5, 1e-4, {}}}; }

  /// Centres of the layers crossed from z_from to z_to, through the probe.
  std::vector<double> crossed_z(sand::material_probe& probe, double z_from, double z_to, int direction) {
    std::vector<double> out;
    for (auto const& l : probe.crossed_layers(pos_3d(0., 0., z_from), 0., 0., direction, z_to)) {
      out.push_back(l.z);
    }
    return out;
  }

  /**
   * A budget with lookup state: each probe gets a counter, which crossed_layers() increments and returns as the z of
   * a single layer. The budget itself is const and shared.
   */
  class counting_budget : public sand::material_budget {
   public:
    struct counter : lookup_state {
      int calls = 0;
    };

    std::unique_ptr<lookup_state> make_lookup_state() const override { return std::make_unique<counter>(); }

    std::vector<sand::material_layer> crossed_layers(lookup_state* st, const pos_3d&, double, double, int,
                                                     double) const override {
      auto* c = dynamic_cast<counter*>(st);
      BOOST_REQUIRE(c);
      ++c->calls;
      return {layer_at(c->calls)};
    }

    std::string description() const override { return "counting budget"; }
  };

  /// The counter value returned by one query of a counting_budget probe.
  double count(sand::material_probe& probe) {
    auto const layers = probe.crossed_layers(pos_3d(0., 0., 0.), 0., 0., +1, 1.);
    BOOST_REQUIRE_EQUAL(layers.size(), 1u);
    return layers.front().z;
  }

  bool contains(const std::string& s, const char* what) { return s.find(what) != std::string::npos; }

} // namespace

BOOST_AUTO_TEST_SUITE(interval)

// Half-open interval according to the direction of motion: (lo, hi] for direction +1, [lo, hi) for direction -1,
// layers ordered from the starting plane towards the target. A layer on a plane belongs to the segment arriving there
// along the motion. (Moved from the test of the Kalman material, with the same cases.)
BOOST_AUTO_TEST_CASE(fixed_budget_interval) {
  sand::fixed_material_budget const mb({layer_at(30.), layer_at(10.), layer_at(20.), layer_at(0.)});
  sand::material_probe probe(mb);
  using v = std::vector<double>;
  // Along the motion: starting plane excluded, target plane included
  BOOST_TEST(crossed_z(probe, 10., 30., +1) == v({20., 30.}), boost::test_tools::per_element());
  BOOST_TEST(crossed_z(probe, 30., 0., -1) == v({20., 10., 0.}), boost::test_tools::per_element());
  // Against the motion: starting plane included, target plane excluded, so the reverse crosses the same layers
  BOOST_TEST(crossed_z(probe, 30., 10., +1) == v({30., 20.}), boost::test_tools::per_element());
  BOOST_TEST(crossed_z(probe, 0., 30., -1) == v({0., 10., 20.}), boost::test_tools::per_element());
  BOOST_CHECK(crossed_z(probe, 30., 30., +1).empty());
  BOOST_CHECK(crossed_z(probe, 30., 30., -1).empty());
  BOOST_CHECK(sand::layer_in_interval(30., 10., 30., +1));
  BOOST_CHECK(!sand::layer_in_interval(10., 10., 30., +1));
  BOOST_CHECK(sand::layer_in_interval(10., 10., 30., -1));
  BOOST_CHECK(!sand::layer_in_interval(30., 10., 30., -1));
}

// The fixed budget ignores x, y and the slopes, keeps the layers as given, and queried directly (no lookup state)
// gives the same layers as through a probe.
BOOST_AUTO_TEST_CASE(fixed_budget_ignores_xy_and_slopes) {
  sand::fixed_material_budget const mb({layer_at(20.), layer_at(10.)});
  BOOST_CHECK(mb.make_lookup_state() == nullptr);
  BOOST_CHECK_EQUAL(mb.description(), "fixed material budget, 2 layers");
  auto const ref = mb.crossed_layers(nullptr, pos_3d(0., 0., 0.), 0., 0., +1, 25.);
  BOOST_REQUIRE_EQUAL(ref.size(), 2u);
  BOOST_CHECK_EQUAL(ref[0].z, 10.);
  BOOST_CHECK_EQUAL(ref[1].z, 20.);
  BOOST_CHECK_EQUAL(ref[0].thickness, 4.);
  BOOST_CHECK_EQUAL(ref[0].material.name, "test");
  BOOST_CHECK_EQUAL(ref[0].material.radiation_length, 100.);
  sand::material_probe probe(mb);
  auto const other = probe.crossed_layers(pos_3d(-300., 500., 0.), 0.7, -0.4, +1, 25.);
  BOOST_REQUIRE_EQUAL(other.size(), 2u);
  BOOST_CHECK_EQUAL(other[0].z, 10.);
  BOOST_CHECK_EQUAL(other[1].z, 20.);
  sand::fixed_material_budget const empty({});
  sand::material_probe empty_probe(empty);
  BOOST_CHECK(crossed_z(empty_probe, -1e6, 1e6, +1).empty());
  BOOST_CHECK_EQUAL(empty.description(), "fixed material budget, 0 layers");
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(probe)

// A default-constructed probe is unbound: operator bool is false and a query throws with a clear message.
BOOST_AUTO_TEST_CASE(unbound) {
  sand::material_probe probe;
  BOOST_CHECK(!probe);
  BOOST_CHECK_THROW(probe.crossed_layers(pos_3d(0., 0., 0.), 0., 0., +1, 10.), ufw::exception);
  try {
    probe.crossed_layers(pos_3d(0., 0., 0.), 0., 0., +1, 10.);
  } catch (const ufw::exception& e) {
    BOOST_CHECK(contains(e.what(), "unbound probe"));
  }
}

// Move construction and move assignment leave the source unbound and the target bound to the same budget.
BOOST_AUTO_TEST_CASE(move) {
  sand::fixed_material_budget const mb({layer_at(5.)});
  sand::material_probe a(mb);
  BOOST_CHECK(static_cast<bool>(a));
  sand::material_probe b(std::move(a));
  BOOST_CHECK(!a); // NOLINT(bugprone-use-after-move): the moved-from state is specified
  BOOST_CHECK(static_cast<bool>(b));
  BOOST_CHECK_THROW(a.crossed_layers(pos_3d(0., 0., 0.), 0., 0., +1, 10.), ufw::exception);
  BOOST_CHECK(crossed_z(b, 0., 10., +1) == std::vector<double>({5.}));
  sand::material_probe c;
  c = std::move(b);
  BOOST_CHECK(!b); // NOLINT(bugprone-use-after-move)
  BOOST_CHECK(static_cast<bool>(c));
  BOOST_CHECK(crossed_z(c, 0., 10., +1) == std::vector<double>({5.}));
}

// With a budget that has lookup state, each probe has its own: two probes of the same const budget count their own
// queries, and moving a probe carries its state.
BOOST_AUTO_TEST_CASE(separate_lookup_states) {
  counting_budget const budget;
  sand::material_probe p1(budget);
  sand::material_probe p2(budget);
  BOOST_CHECK_EQUAL(count(p1), 1.);
  BOOST_CHECK_EQUAL(count(p1), 2.);
  BOOST_CHECK_EQUAL(count(p1), 3.);
  BOOST_CHECK_EQUAL(count(p2), 1.);
  BOOST_CHECK_EQUAL(count(p1), 4.);
  sand::material_probe p3(std::move(p1));
  BOOST_CHECK_EQUAL(count(p3), 5.);
  BOOST_CHECK_EQUAL(count(p2), 2.);
  // A new probe starts a new state
  sand::material_probe p4(budget);
  BOOST_CHECK_EQUAL(count(p4), 1.);
  BOOST_CHECK_EQUAL(budget.description(), "counting budget");
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
