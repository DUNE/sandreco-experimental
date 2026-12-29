#define BOOST_TEST_MODULE material_types
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <material/material_map.hpp>
#include <material/material_properties.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <random>
#include <utility>
#include <vector>

// The material types alone, without geometry: the interval convention, sand::material_map, and the radiation lengths
// crossed along a straight line.
// sand::material_table is tested in material_table.test.cpp.

using sand::dir_3d;
using sand::material_map;
using sand::pos_3d;

namespace {

  /// A layer of a made-up material centred at z (only z matters for the map).
  sand::material_layer layer_at(double z) { return {z, 4., {"test", 1., 100., 0.5, 1e-4, {}}}; }

  /// Centres of the layers crossed from z_from to z_to by a particle that moves towards direction * z
  std::vector<double> crossed_z(const material_map& m, double z_from, double z_to, int direction) {
    std::vector<double> out;
    for (auto const& l : m.crossed_layers(pos_3d(0., 0., z_from), dir_3d(0., 0., direction), z_to)) {
      out.push_back(l.z);
    }
    return out;
  }

} // namespace

BOOST_AUTO_TEST_SUITE(interval)

// Half-open interval according to the direction of motion: (lo, hi] for direction +1, [lo, hi) for direction -1,
// layers ordered from the starting plane towards the target. A layer on a plane belongs to the segment arriving there
// along the motion.
BOOST_AUTO_TEST_CASE(interval_follows_the_motion) {
  material_map const mb({layer_at(30.), layer_at(10.), layer_at(20.), layer_at(0.)});
  using v = std::vector<double>;
  // Along the motion: starting plane excluded, target plane included
  BOOST_TEST(crossed_z(mb, 10., 30., +1) == v({20., 30.}), boost::test_tools::per_element());
  BOOST_TEST(crossed_z(mb, 30., 0., -1) == v({20., 10., 0.}), boost::test_tools::per_element());
  // Against the motion: starting plane included, target plane excluded, so the reverse crosses the same layers
  BOOST_TEST(crossed_z(mb, 30., 10., +1) == v({30., 20.}), boost::test_tools::per_element());
  BOOST_TEST(crossed_z(mb, 0., 30., -1) == v({0., 10., 20.}), boost::test_tools::per_element());
  BOOST_CHECK(crossed_z(mb, 30., 30., +1).empty());
  BOOST_CHECK(crossed_z(mb, 30., 30., -1).empty());
  BOOST_CHECK(sand::layer_in_interval(30., 10., 30., +1));
  BOOST_CHECK(!sand::layer_in_interval(10., 10., 30., +1));
  BOOST_CHECK(sand::layer_in_interval(10., 10., 30., -1));
  BOOST_CHECK(!sand::layer_in_interval(30., 10., 30., -1));
}

// x, y and the slopes do not matter, and the layers come out as they were given.
BOOST_AUTO_TEST_CASE(ignores_xy_and_slopes) {
  material_map const m({layer_at(20.), layer_at(10.)});
  auto const layers = m.crossed_layers(pos_3d(-300., 500., 0.), dir_3d(0.7, -0.4, 1.), 25.);
  BOOST_REQUIRE_EQUAL(layers.size(), 2u);
  BOOST_CHECK_EQUAL(layers[0].z, 10.);
  BOOST_CHECK_EQUAL(layers[1].z, 20.);
  BOOST_CHECK_EQUAL(layers[0].thickness, 4.);
  BOOST_CHECK_EQUAL(layers[0].material.name, "test");
  BOOST_CHECK_EQUAL(layers[0].material.radiation_length, 100.);
  BOOST_CHECK(crossed_z(material_map({}), -1e6, 1e6, +1).empty());
}

// The search gives the layers of a scan of the whole list with layer_in_interval(), for random planes and planes on
// a layer, along and against the motion.
BOOST_AUTO_TEST_CASE(same_layers_as_a_scan) {
  std::mt19937 rng(158);
  std::uniform_real_distribution<double> random_z(-50., 1050.);
  std::vector<sand::material_layer> layers;
  for (int i = 0; i < 300; ++i) {
    layers.push_back(layer_at(random_z(rng)));
  }
  material_map const m(layers);
  std::vector<double> z;
  std::transform(layers.begin(), layers.end(), std::back_inserter(z), [](auto const& l) { return l.z; });
  std::sort(z.begin(), z.end());
  for (int k = 0; k < 2000; ++k) {
    double const from = random_z(rng);
    double const to   = k % 10 == 0 ? z[k % z.size()] : random_z(rng);
    for (int direction : {+1, -1}) {
      std::vector<double> expected;
      std::copy_if(z.begin(), z.end(), std::back_inserter(expected),
                   [&](double l) { return sand::layer_in_interval(l, from, to, direction); });
      if (to < from) {
        std::reverse(expected.begin(), expected.end());
      }
      BOOST_CHECK(crossed_z(m, from, to, direction) == expected);
    }
  }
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

} // namespace

// The radiation lengths along z are the sum of thickness / X0 of the layers in the interval of crossed_layers(), written out by
// hand. The sum of a few terms is the same as the hand sum to the rounding of the additions: 1e-14 relative bounds it.
BOOST_AUTO_TEST_CASE(hand_sum_along_z) {
  material_map const mb(toy());
  // Along the motion from 10 to 40: (10, 40], the layers at 20, 30 and 40
  double const by_hand = 1. / 50. + 3. / 300. + 5. / 89.;
  BOOST_CHECK_CLOSE(mb.radiation_lengths(pos_3d(0., 0., 10.), dir_3d(0., 0., 1.), 40.), by_hand, 1e-12); // percent
  // Direction -1: [10, 40), the layers at 10, 20 and 30
  double const by_hand_minus = 4. / 193.2 + 1. / 50. + 3. / 300.;
  BOOST_CHECK_CLOSE(mb.radiation_lengths(pos_3d(0., 0., 40.), dir_3d(0., 0., -1.), 10.), by_hand_minus, 1e-12);
  // The whole toy
  double const all = 2. / 100. + 4. / 193.2 + 1. / 50. + 3. / 300. + 5. / 89.;
  BOOST_CHECK_CLOSE(mb.radiation_lengths(pos_3d(0., 0., -1.), dir_3d(0., 0., 1.), 41.), all, 1e-12);
}

// An inclined line: each layer counts with the path length thickness * sqrt(1 + tx^2 + ty^2). With tx = 0.3 and
// ty = -0.4 the factor is sqrt(1.25).
BOOST_AUTO_TEST_CASE(inclined_line) {
  material_map const mb(toy());
  double const along_z = mb.radiation_lengths(pos_3d(0., 0., -5.), dir_3d(0., 0., 1.), 45.);
  double const tilted  = mb.radiation_lengths(pos_3d(0., 0., -5.), dir_3d(0.3, -0.4, 1.), 45.);
  BOOST_CHECK_CLOSE(tilted, along_z * std::sqrt(1.25), 1e-12);
  double const by_hand = (2. / 100. + 4. / 193.2 + 1. / 50. + 3. / 300. + 5. / 89.) * std::sqrt(1.25);
  BOOST_CHECK_CLOSE(tilted, by_hand, 1e-12);
}

// A range with no layer, and an empty range, give zero exactly; so does a map without layers.
BOOST_AUTO_TEST_CASE(no_layer) {
  material_map const mb(toy());
  BOOST_CHECK_EQUAL(mb.radiation_lengths(pos_3d(0., 0., 11.), dir_3d(0.2, 0.1, 1.), 19.), 0.);
  BOOST_CHECK_EQUAL(mb.radiation_lengths(pos_3d(0., 0., 50.), dir_3d(0.2, 0.1, 1.), 1000.), 0.);
  BOOST_CHECK_EQUAL(mb.radiation_lengths(pos_3d(0., 0., 20.), dir_3d(0.2, 0.1, 1.), 20.), 0.);
  // Along the motion the layer on the starting plane is not counted: (20, 25] is empty
  BOOST_CHECK_EQUAL(mb.radiation_lengths(pos_3d(0., 0., 20.), dir_3d(0., 0., 1.), 25.), 0.);
  material_map const empty({});
  BOOST_CHECK_EQUAL(empty.radiation_lengths(pos_3d(0., 0., -1e6), dir_3d(0.5, 0.5, 1.), 1e6), 0.);
}

// The same line between the same planes, started from either plane, crosses the same layers: the interval depends on
// the direction of motion, not on which plane is the start. A fit along the motion (from the first site to the last)
// and one against it (from the last to the first) therefore get the same radiation lengths. The layers on the two
// planes (10 and 40) are where the result would differ if the interval followed the order of the planes. The sums are
// in opposite orders: equal to the rounding of the additions.
BOOST_AUTO_TEST_CASE(both_directions) {
  material_map const mb(toy());
  for (int direction : {+1, -1}) {
    double const forward =
        mb.radiation_lengths(pos_3d(0., 0., 10.), dir_3d(direction * 0.1, direction * 0.2, direction), 40.);
    double const backward =
        mb.radiation_lengths(pos_3d(0., 0., 40.), dir_3d(direction * 0.1, direction * 0.2, direction), 10.);
    BOOST_CHECK_CLOSE(forward, backward, 1e-12);
  }
  double const plus  = mb.radiation_lengths(pos_3d(0., 0., 10.), dir_3d(0., 0., 1.), 40.);
  double const minus = mb.radiation_lengths(pos_3d(0., 0., 10.), dir_3d(0., 0., -1.), 40.);
  BOOST_CHECK_CLOSE(plus - minus, 5. / 89. - 4. / 193.2, 1e-10);
}

// The line starts at position, on its plane: a layer upstream of the start is not counted.
BOOST_AUTO_TEST_CASE(start_is_the_position) {
  material_map const mb(toy());
  double const t = mb.radiation_lengths(pos_3d(110., -55., 20.), dir_3d(0.5, -0.25, 1.), 40.);
  // (20, 40]: the layers at 30 and 40, not those at 10 and 20
  BOOST_CHECK_CLOSE(t, (3. / 300. + 5. / 89.) * std::sqrt(1.3125), 1e-12);
  // The same line started on the plane 10 adds the layer at 20
  double const from_10 = mb.radiation_lengths(pos_3d(105., -52.5, 10.), dir_3d(0.5, -0.25, 1.), 40.);
  BOOST_CHECK_CLOSE(from_10 - t, 1. / 50. * std::sqrt(1.3125), 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
