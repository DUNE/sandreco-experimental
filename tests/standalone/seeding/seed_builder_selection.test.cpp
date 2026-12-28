#define BOOST_TEST_MODULE seed_builder_selection
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <common/timerange.h>
#include <tracker/seed.h>
#include <tracker/wire_hit.h>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/engine.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <kalman_engine/kalman/session.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <seeding/seed_builder.hpp>
#include <tracker_calibration/tracker_calibration.hpp>
#include <seeding/seed_fit_interface.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>

// The selection of the triplets through the public interface of the seeding, seed_builder::build(), on the drift
// geometry of the sandreco test data, with the field of sand::geoinfo (0.6 T along x) and a session of the Kalman
// engine. The hits are on the wires of the geometry: for each plane of the stations crossed, the wire nearest to a
// known track, with the TDC that the measurement model of the engine predicts for that track (no smearing), and the
// crossing interval that the hit builder computes from the TDC.
// - One track on three stations gives one seed, on all its hits, with a state within three standard deviations of
//   the seed covariance from the true state (the seed covariance is the uncertainty that the seeder declares).
// - Two tracks apart give two seeds, each on the hits of one track.
// - Too few wires give no seed: the stations of the clean track with two wires each (6, below min_wires 7). Nor do
//   nine wires on stations too far apart for a triplet (two stations skipped between each, max_gap 1).
// - The seeds do not depend on the order of the keys nor on the order of the hits in the store: the same seeds, in
//   the same order, on the same wires, with the same plane and ndf; their states, chi2 and covariances agree within
//   the rounding of the fit, which sums over the hits in the order of the keys (s_order_tolerance).
// The tracks of the test are among those that the seeder finds. On three stations only, the circle through the wire
// positions (the points do not use the drift distance) can start the time fit far from the true state, and the fit
// can then converge to another minimum, rejected by max_chi2_ndf: the true state has chi2 0 on the same hits. A track
// on more stations has more triplets to try.
// The context is made here: the one of tracker_test_context.hpp has no engine.

namespace kf = sand::tracker::kalman;
using sand::tracker::state;
using sand::tracker::z_direction;
namespace sd = sand::tracker::seeding;
using sand::geoinfo;

namespace {

  /// The context of the test: geometry, sand::geoinfo, the engine without material (the seeding propagates in the
  /// field only) and the seed builder, with the configurations of the framework tests
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      auto const engine = ufw::json::parse(R"({
        "propagator" : { "max_step" : 50.0, "max_slope" : 1000.0 },
        "daf" : { "temperatures" : [81.0, 81.0, 9.0, 4.0, 1.0, 1.0], "chi2_cut" : 9.0, "max_iterations" : 10,
                  "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
                  "initial_weights" : "equal", "final_prior_scale" : 10000.0 }
      })");
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", sand::test::tracker_geoinfo_config()},
            {"sand::tracker::tracker_calibration", sand::test::tracker_calibration_config(0.)},
            {"sand::tracker::tracker_material", {{"type", "none"}}},
            {"sand::tracker::kalman::engine", engine},
            {"sand::tracker::seeding::seed_builder", sand::test::tracker_seed_builder_config()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  const geoinfo::tracker_info& tracker() { return context().instance<geoinfo>().tracker(); }
  const sand::tracker::tracker_calibration& calibration() {
    return context().instance<sand::tracker::tracker_calibration>();
  }
  const kf::engine& engine() { return context().instance<kf::engine>(); }
  const sd::seed_builder& builder() { return context().instance<sd::seed_builder>(); }

  /// The window of the hits: their times are about s_t0
  constexpr double s_t0 = 100.;
  const sand::reco::timerange s_window(s_t0, 0., 500.);

  /// A hit of a track on a wire of the geometry, before it goes into a store
  struct true_hit {
    const geoinfo::tracker_info::wire* wire;
    double tdc;
  };

  /**
   * The hits of a track on the stations of the given positions along z: in each plane, the wire nearest to the track at the z of
   * the plane, if the track passes within its drift radius, with the TDC that wire_time() predicts. planes_per_station
   * limits the planes used in each station (the first ones).
   */
  std::vector<true_hit> hits_of(const state& truth, const std::vector<std::size_t>& stations,
                                std::size_t planes_per_station = static_cast<std::size_t>(-1)) {
    auto kfs = engine().make_session();
    std::vector<true_hit> out;
    for (auto const s : stations) {
      auto const& planes = tracker().planes(*tracker().get_station_by_z_order(s));
      for (std::size_t ip = 0; ip < planes.size() && ip < planes_per_station; ++ip) {
        auto const at_plane = kfs.propagate_in_field(truth, planes[ip].z, sd::s_seed_time_particle);
        BOOST_TEST_REQUIRE(at_plane.has_value());
        const geoinfo::tracker_info::wire* nearest = nullptr;
        double best                                = HUGE_VAL;
        for (auto const* w : planes[ip].wires) {
          double d, L;
          kf::detail::wire_distance(at_plane->out.par, kf::to_wire_geometry(*w), d, L);
          if (std::abs(d) < best) {
            best    = std::abs(d);
            nearest = w;
          }
        }
        BOOST_TEST_REQUIRE(nearest != nullptr);
        BOOST_TEST_REQUIRE(best < nearest->max_radius);
        auto const wg   = kf::to_wire_geometry(*nearest);
        auto const on_w = kfs.propagate_in_field(truth, wg.z(), sd::s_seed_time_particle);
        BOOST_TEST_REQUIRE(on_w.has_value());
        auto const tdc = kf::wire_time(on_w->out, wg, kf::wire_side(on_w->out, wg), calibration().at(*nearest)).value;
        out.push_back({nearest, tdc});
      }
    }
    return out;
  }

  /// The store of the hits, in their order; the crossing interval as the hit builder computes it
  sand::tracker::tracker_hits store_of(const std::vector<true_hit>& in) {
    sand::tracker::tracker_hits hits;
    for (auto const& h : in) {
      auto const t =
          sand::test::crossing_interval(h.tdc, h.wire->max_radius, h.wire->length(), calibration().at(*h.wire));
      hits.push_back(sand::tracker::wire_hit(hits.size(), h.wire->daq_channel, h.tdc, t));
    }
    return hits;
  }

  /// All the keys of a store, in its order
  std::vector<sand::tracker::tracker_hits_index> keys_of(const sand::tracker::tracker_hits& hits) {
    std::vector<sand::tracker::tracker_hits_index> keys;
    for (std::size_t i = 0; i < hits.size(); ++i) {
      keys.push_back(hits.key(i));
    }
    return keys;
  }

  /// The seeds of all the hits of a store
  sd::build_result seeds_of(const sand::tracker::tracker_hits& hits,
                            const std::vector<sand::tracker::tracker_hits_index>& keys) {
    auto kfs = engine().make_session();
    return builder().build(hits, keys, 0, s_window, kfs);
  }

  /// The wires of the hits of a seed (their DAQ channels)
  std::set<std::uint64_t> wires_of(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits) {
    std::set<std::uint64_t> out;
    for (auto const& k : s.hits) {
      out.insert(hits[k.get()].channel().raw);
    }
    return out;
  }

  std::set<std::uint64_t> wires_of(const std::vector<true_hit>& in) {
    std::set<std::uint64_t> out;
    for (auto const& h : in) {
      out.insert(h.wire->daq_channel.raw);
    }
    return out;
  }

  /**
   * A track that starts 10 mm upstream of the first plane of the tracker, at the position (dx, dy) from the middle of
   * the middle wire of that plane, with slopes tx, ty and momentum p of charge q (MeV), at time s_t0.
   */
  state track(double dx, double dy, double tx, double ty, double p, int q) {
    auto const& wires = tracker().get_plane_by_z_order(0)->wires;
    auto const* w     = wires[wires.size() / 2];
    state s;
    s.z            = tracker().get_plane_by_z_order(0)->z - 10.;
    s.motion          = z_direction::downstream;
    s.par[state::X]   = 0.5 * (w->head.x() + w->tail.x()) + dx;
    s.par[state::Y]   = 0.5 * (w->head.y() + w->tail.y()) + dy;
    s.par[state::TX]  = tx;
    s.par[state::TY]  = ty;
    s.par[state::QOP] = q / p;
    s.par[state::T]   = s_t0;
    return s;
  }

  /// The tolerance of the state of a seed built from the same hits in another order, in standard deviations of the
  /// seed: the time fit sums over the hits in the order of the keys, so the order changes the rounding (2e-12 standard
  /// deviations measured), not the result. 1e-9 is a thousand times that and nine orders below the uncertainty
  /// declared by the seeder.
  constexpr double s_order_tolerance = 1e-9;

  /// Seeds b and a, built from the same hits in other orders, have the same wires, plane and ndf, and states, chi2 and
  /// covariances within the rounding of the fit
  void same_seed(const sand::tracker::seed& a, const sand::tracker::tracker_hits& hits_a, const sand::tracker::seed& b,
                 const sand::tracker::tracker_hits& hits_b) {
    BOOST_TEST((wires_of(a, hits_a) == wires_of(b, hits_b)));
    BOOST_TEST(a.hits.size() == b.hits.size());
    BOOST_TEST(a.z == b.z);
    BOOST_TEST(a.ndf == b.ndf);
    BOOST_TEST(std::abs(a.chi2 - b.chi2) <= s_order_tolerance);
    for (std::size_t i = 0; i < sand::tracker::track::state_size; ++i) {
      double const sigma = std::sqrt(a.cov(i, i));
      BOOST_TEST_INFO("parameter " << i << ": " << a.state[i] << ", " << b.state[i]);
      BOOST_TEST(std::abs(a.state[i] - b.state[i]) <= s_order_tolerance * sigma);
      for (std::size_t j = 0; j <= i; ++j) {
        double const scale = sigma * std::sqrt(a.cov(j, j));
        BOOST_TEST(std::abs(a.cov(i, j) - b.cov(i, j)) <= s_order_tolerance * scale);
      }
    }
  }

} // namespace

BOOST_AUTO_TEST_CASE(one_track_gives_one_seed_on_its_hits) {
  auto const truth = track(100., 3., 0.1, -0.15, 1000., -1);
  auto const in    = hits_of(truth, {1, 2, 3});
  BOOST_TEST_MESSAGE(in.size() << " hits on three stations");
  BOOST_TEST_REQUIRE(in.size() >= 7u);
  auto const hits = store_of(in);
  auto const r    = seeds_of(hits, keys_of(hits));
  BOOST_TEST(r.quality_failed == 0u);
  BOOST_TEST_REQUIRE(r.seeds.size() == 1u);
  auto const& s = r.seeds.front();
  BOOST_TEST(s.window == 0u);
  BOOST_TEST(s.hits.size() == in.size());
  BOOST_TEST(wires_of(s, hits) == wires_of(in), boost::test_tools::per_element());
  // The state of the seed against the true state on the same z, in units of the seed covariance
  auto kfs           = engine().make_session();
  auto const true_at = kfs.propagate_in_field(truth, s.z, sd::s_seed_time_particle);
  BOOST_TEST_REQUIRE(true_at.has_value());
  auto const seed_state = sd::to_kalman_state(s);
  for (std::size_t i = 0; i < 6; ++i) {
    double const sigma = std::sqrt(seed_state.cov(i, i));
    double const pull  = (seed_state.par[i] - true_at->out.par[i]) / sigma;
    BOOST_TEST_INFO("parameter " << i << ": seed " << seed_state.par[i] << ", true " << true_at->out.par[i]
                                 << ", sigma " << sigma);
    BOOST_TEST(std::abs(pull) < 3.);
  }
  BOOST_TEST(seed_state.qop() * truth.qop() > 0.); // the sign of the charge
}

BOOST_AUTO_TEST_CASE(two_tracks_apart_do_not_mix_their_hits) {
  auto const a = hits_of(track(100., 3., 0.1, -0.15, 1000., -1), {1, 2, 3});
  auto const b = hits_of(track(-400., -300., -0.05, 0.1, 800., -1), {1, 2, 3});
  BOOST_TEST_REQUIRE(a.size() >= 7u);
  BOOST_TEST_REQUIRE(b.size() >= 7u);
  // The hits of the two tracks interleaved in the store
  std::vector<true_hit> in;
  for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
    if (i < a.size()) {
      in.push_back(a[i]);
    }
    if (i < b.size()) {
      in.push_back(b[i]);
    }
  }
  auto const hits = store_of(in);
  auto const r    = seeds_of(hits, keys_of(hits));
  BOOST_TEST_REQUIRE(r.seeds.size() == 2u);
  auto const wa = wires_of(a), wb = wires_of(b);
  std::size_t of_a = 0, of_b = 0;
  for (auto const& s : r.seeds) {
    auto const w = wires_of(s, hits);
    if (w == wa) {
      ++of_a;
    } else if (w == wb) {
      ++of_b;
    }
  }
  BOOST_TEST(of_a == 1u);
  BOOST_TEST(of_b == 1u);
}

// The track of one_track_gives_one_seed_on_its_hits, with fewer hits
BOOST_AUTO_TEST_CASE(too_few_wires_give_no_seed) {
  auto const truth = track(100., 3., 0.1, -0.15, 1000., -1);
  // The same three stations with two of their three planes: six wires, below min_wires (7)
  {
    auto const in = hits_of(truth, {1, 2, 3}, 2);
    BOOST_TEST_REQUIRE(in.size() == 6u);
    auto const hits = store_of(in);
    BOOST_TEST(seeds_of(hits, keys_of(hits)).seeds.empty());
  }
  // Nine wires on three stations two stations apart: no triplet, which skips at most max_gap (1) stations in all
  {
    auto const in = hits_of(truth, {1, 4, 7});
    BOOST_TEST_REQUIRE(in.size() >= 7u);
    auto const hits = store_of(in);
    BOOST_TEST(seeds_of(hits, keys_of(hits)).seeds.empty());
  }
}

BOOST_AUTO_TEST_CASE(seeds_do_not_depend_on_the_order_of_the_hits) {
  auto const a = hits_of(track(100., 3., 0.1, -0.15, 1000., -1), {1, 2, 3});
  auto const b = hits_of(track(-400., -300., -0.05, 0.1, 800., -1), {1, 2, 3});
  std::vector<true_hit> in(a);
  in.insert(in.end(), b.begin(), b.end());
  auto const hits      = store_of(in);
  auto const keys      = keys_of(hits);
  auto const reference = seeds_of(hits, keys);
  BOOST_TEST_REQUIRE(reference.seeds.size() == 2u);
  // The keys in other orders, and the hits in the reverse order in the store: the same seeds
  auto reversed = keys;
  std::reverse(reversed.begin(), reversed.end());
  auto rotated = keys;
  std::rotate(rotated.begin(), rotated.begin() + static_cast<std::ptrdiff_t>(keys.size() / 3), rotated.end());
  for (auto const* order : {&reversed, &rotated}) {
    auto const r = seeds_of(hits, *order);
    BOOST_TEST_REQUIRE(r.seeds.size() == reference.seeds.size());
    for (std::size_t i = 0; i < r.seeds.size(); ++i) {
      same_seed(reference.seeds[i], hits, r.seeds[i], hits);
    }
  }
  std::vector<true_hit> backwards(in.rbegin(), in.rend());
  auto const other = store_of(backwards);
  auto const r     = seeds_of(other, keys_of(other));
  BOOST_TEST_REQUIRE(r.seeds.size() == reference.seeds.size());
  for (std::size_t i = 0; i < r.seeds.size(); ++i) {
    same_seed(reference.seeds[i], hits, r.seeds[i], other);
  }
}

FIX_TEST_EXIT
