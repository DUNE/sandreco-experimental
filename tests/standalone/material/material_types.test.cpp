#define BOOST_TEST_MODULE material_types
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <material/material_budget.hpp>
#include <material/material_properties.hpp>

#include <ufw/utils.hpp>

#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// The material types alone, without geometry: the interval convention, sand::fixed_material_budget, the radiation
// lengths crossed along a straight line, sand::material_probe (bound, unbound, moved) and a budget with lookup state.
// sand::material_table is tested in material_table.test.cpp.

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

BOOST_AUTO_TEST_SUITE(radiation_lengths)

namespace {

  /// A layer of a made-up material with its own thickness and radiation length.
  sand::material_layer slab(double z, double thickness, double x0) {
    return {z, thickness, {"test", 1., x0, 0.5, 1e-4, {}}};
  }

  /// Layers at 0, 10, 20, 30 and 40 mm with different thicknesses and radiation lengths.
  std::vector<sand::material_layer> toy() {
    return {slab(0., 2., 100.), slab(10., 4., 193.2), slab(20., 1., 50.), slab(30., 3., 300.), slab(40., 5., 89.)};
  }

  /**
   * A budget that records the starting position and slopes of its last query, and reports the layers of a fixed
   * budget: to see the point of the line that radiation_lengths() passes to crossed_layers().
   */
  class recording_budget : public sand::material_budget {
   public:
    explicit recording_budget(std::vector<sand::material_layer> layers) : m_fixed(std::move(layers)) {}
    std::vector<sand::material_layer> crossed_layers(lookup_state* st, const pos_3d& position, double tx, double ty,
                                                     int direction, double z_target) const override {
      last_position = position;
      last_tx       = tx;
      last_ty       = ty;
      return m_fixed.crossed_layers(st, position, tx, ty, direction, z_target);
    }
    std::string description() const override { return "recording budget"; }
    mutable pos_3d last_position{0., 0., 0.};
    mutable double last_tx{0}, last_ty{0};

   private:
    sand::fixed_material_budget m_fixed;
  };

  /// A model that gives its own value: an override of radiation_lengths() is what a probe returns.
  class constant_budget : public sand::material_budget {
   public:
    std::vector<sand::material_layer> crossed_layers(lookup_state*, const pos_3d&, double, double, int,
                                                     double) const override {
      return {};
    }
    double radiation_lengths(lookup_state*, const pos_3d&, double, double, int, double) const override { return 0.25; }
    std::string description() const override { return "constant budget"; }
  };

} // namespace

// The radiation lengths along z are the sum of thickness / X0 of the layers in the interval of crossed_layers(), written out by
// hand. The sum of a few terms is the same as the hand sum to the rounding of the additions: 1e-14 relative bounds it.
BOOST_AUTO_TEST_CASE(hand_sum_along_z) {
  sand::fixed_material_budget const mb(toy());
  sand::material_probe probe(mb);
  // Along the motion from 10 to 40: (10, 40], the layers at 20, 30 and 40
  double const by_hand = 1. / 50. + 3. / 300. + 5. / 89.;
  BOOST_CHECK_CLOSE(probe.radiation_lengths(pos_3d(0., 0., 10.), 0., 0., +1, 40.), by_hand, 1e-12); // percent
  // Direction -1: [10, 40), the layers at 10, 20 and 30
  double const by_hand_minus = 4. / 193.2 + 1. / 50. + 3. / 300.;
  BOOST_CHECK_CLOSE(probe.radiation_lengths(pos_3d(0., 0., 40.), 0., 0., -1, 10.), by_hand_minus, 1e-12);
  // The whole toy, and the budget queried directly without a probe
  double const all = 2. / 100. + 4. / 193.2 + 1. / 50. + 3. / 300. + 5. / 89.;
  BOOST_CHECK_CLOSE(mb.radiation_lengths(nullptr, pos_3d(0., 0., -1.), 0., 0., +1, 41.), all, 1e-12);
}

// An inclined line: each layer counts with the path length thickness * sqrt(1 + tx^2 + ty^2). With tx = 0.3 and
// ty = -0.4 the factor is sqrt(1.25).
BOOST_AUTO_TEST_CASE(inclined_line) {
  sand::fixed_material_budget const mb(toy());
  sand::material_probe probe(mb);
  double const along_z = probe.radiation_lengths(pos_3d(0., 0., -5.), 0., 0., +1, 45.);
  double const tilted  = probe.radiation_lengths(pos_3d(0., 0., -5.), 0.3, -0.4, +1, 45.);
  BOOST_CHECK_CLOSE(tilted, along_z * std::sqrt(1.25), 1e-12);
  double const by_hand = (2. / 100. + 4. / 193.2 + 1. / 50. + 3. / 300. + 5. / 89.) * std::sqrt(1.25);
  BOOST_CHECK_CLOSE(tilted, by_hand, 1e-12);
}

// A range with no layer, and an empty range, give zero exactly; so does a budget without layers.
BOOST_AUTO_TEST_CASE(no_layer) {
  sand::fixed_material_budget const mb(toy());
  sand::material_probe probe(mb);
  BOOST_CHECK_EQUAL(probe.radiation_lengths(pos_3d(0., 0., 11.), 0.2, 0.1, +1, 19.), 0.);
  BOOST_CHECK_EQUAL(probe.radiation_lengths(pos_3d(0., 0., 50.), 0.2, 0.1, +1, 1000.), 0.);
  BOOST_CHECK_EQUAL(probe.radiation_lengths(pos_3d(0., 0., 20.), 0.2, 0.1, +1, 20.), 0.);
  // Along the motion the layer on the starting plane is not counted: (20, 25] is empty
  BOOST_CHECK_EQUAL(probe.radiation_lengths(pos_3d(0., 0., 20.), 0., 0., +1, 25.), 0.);
  sand::fixed_material_budget const empty({});
  sand::material_probe empty_probe(empty);
  BOOST_CHECK_EQUAL(empty_probe.radiation_lengths(pos_3d(0., 0., -1e6), 0.5, 0.5, +1, 1e6), 0.);
}

// The same line between the same planes, started from either plane, crosses the same layers: the interval depends on
// the direction of motion, not on which plane is the start. A fit along the motion (from the first site to the last)
// and one against it (from the last to the first) therefore get the same radiation lengths. The layers on the two
// planes (10 and 40) are where the result would differ if the interval followed the order of the planes. The sums are
// in opposite orders: equal to the rounding of the additions.
BOOST_AUTO_TEST_CASE(both_directions) {
  sand::fixed_material_budget const mb(toy());
  sand::material_probe probe(mb);
  for (int direction : {+1, -1}) {
    double const forward  = probe.radiation_lengths(pos_3d(0., 0., 10.), 0.1, 0.2, direction, 40.);
    double const backward = probe.radiation_lengths(pos_3d(0., 0., 40.), 0.1, 0.2, direction, 10.);
    BOOST_CHECK_CLOSE(forward, backward, 1e-12);
  }
  double const plus  = probe.radiation_lengths(pos_3d(0., 0., 10.), 0., 0., +1, 40.);
  double const minus = probe.radiation_lengths(pos_3d(0., 0., 10.), 0., 0., -1, 40.);
  BOOST_CHECK_CLOSE(plus - minus, 5. / 89. - 4. / 193.2, 1e-10);
}

// The line starts at position, on its plane z = position.z(), as in crossed_layers(): the base implementation passes
// the position and the slopes to crossed_layers() unchanged, and a layer upstream of the start is not counted.
BOOST_AUTO_TEST_CASE(start_is_the_position) {
  recording_budget const mb(toy());
  sand::material_probe probe(mb);
  double const t = probe.radiation_lengths(pos_3d(110., -55., 20.), 0.5, -0.25, +1, 40.);
  BOOST_CHECK_EQUAL(mb.last_position.x(), 110.);
  BOOST_CHECK_EQUAL(mb.last_position.y(), -55.);
  BOOST_CHECK_EQUAL(mb.last_position.z(), 20.);
  BOOST_CHECK_EQUAL(mb.last_tx, 0.5);
  BOOST_CHECK_EQUAL(mb.last_ty, -0.25);
  // (20, 40]: the layers at 30 and 40, not those at 10 and 20
  BOOST_CHECK_CLOSE(t, (3. / 300. + 5. / 89.) * std::sqrt(1.3125), 1e-12);
  // The same line started on the plane 10 adds the layer at 20
  double const from_10 = probe.radiation_lengths(pos_3d(105., -52.5, 10.), 0.5, -0.25, +1, 40.);
  BOOST_CHECK_CLOSE(from_10 - t, 1. / 50. * std::sqrt(1.3125), 1e-10);
}

// A model may override radiation_lengths(): the probe returns its value. An unbound probe throws.
BOOST_AUTO_TEST_CASE(override_and_unbound) {
  constant_budget const mb;
  sand::material_probe probe(mb);
  BOOST_CHECK_EQUAL(probe.radiation_lengths(pos_3d(0., 0., 0.), 0., 0., +1, 100.), 0.25);
  sand::material_probe unbound;
  BOOST_CHECK_THROW(unbound.radiation_lengths(pos_3d(0., 0., 0.), 0., 0., +1, 10.), ufw::exception);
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
