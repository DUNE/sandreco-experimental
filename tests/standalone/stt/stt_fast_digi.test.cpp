#define BOOST_TEST_MODULE stt_fast_digi
#include <boost/test/included/unit_test.hpp>

#include <processes/stt/fast_digi/stt_fast_digi.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

// Tests of sand::stt::stt_fast_digi on a wire built by hand: no geometry and no event. The wire lies at y = 90, z = 0,
// from x = -1000 (head, the readout end) to x = 1000.

namespace {

  using wire = sand::geoinfo::stt_info::wire;

  constexpr double v_drift = 0.05;  // mm/ns
  constexpr double v_wire  = 200.0; // mm/ns

  /// The ufw context gives the random engine of the TDC smearing.
  ufw::context& test_context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ctx.init(ufw::json::parse(R"({"contexts": {"keys": 1, "seed": 182}})"));
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  /// A configured process. The window lengths are arguments: 0 makes every arrival open a new digi.
  std::unique_ptr<sand::stt::stt_fast_digi> make_process(double integration_time = 100.0, double dead_time = 50.0) {
    test_context();
    auto p = std::make_unique<sand::stt::stt_fast_digi>();
    ufw::config cfg;
    cfg["drift_velocity"]   = v_drift;
    cfg["wire_velocity"]    = v_wire;
    cfg["sigma_tdc"]        = 3.5;
    cfg["integration_time"] = integration_time;
    cfg["dead_time"]        = dead_time;
    p->configure(cfg);
    return p;
  }

  wire make_wire() {
    wire w;
    w.head       = sand::pos_3d(-1000., 90., 0.);
    w.tail       = sand::pos_3d(1000., 90., 0.);
    w.max_radius = 2.5;
    return w;
  }

  EDEPHit make_hit(const sand::vec_4d& start, const sand::vec_4d& stop, double energy, int id) {
    return EDEPHit(start, stop, energy, energy, std::sqrt((stop.Vect() - start.Vect()).Mag2()), 1, 0, id);
  }

} // namespace

// A zero-length hit is a point: its closest point is the hit itself, at the mean of its start and stop times.
BOOST_AUTO_TEST_CASE(zero_length_hit_is_a_point) {
  auto p       = make_process();
  const wire w = make_wire();
  const sand::vec_4d point(0., 85., 3., 10.);
  const sand::vec_4d later(0., 85., 3., 12.);

  const auto [on_hit, on_wire] = p->closest_points_hit_wire(point, later, v_drift, w);
  BOOST_CHECK_EQUAL(on_hit.X(), 0.);
  BOOST_CHECK_EQUAL(on_hit.Y(), 85.);
  BOOST_CHECK_EQUAL(on_hit.Z(), 3.);
  BOOST_CHECK_EQUAL(on_hit.T(), 11.);
  BOOST_CHECK_EQUAL(on_wire.X(), 0.);
  BOOST_CHECK_EQUAL(on_wire.Y(), 90.);
  // drift over (0, 5, -3)
  BOOST_CHECK_EQUAL(on_wire.T(), 11. + std::sqrt(34.) / v_drift);

  // The digi of a zero-length hit: one signal, at the drift time plus the propagation over 1000 mm to the head.
  const auto digis = p->process_hits_for_wire({make_hit(point, later, 0.002, 7)}, w);
  BOOST_REQUIRE_EQUAL(digis.size(), 1u);
  BOOST_REQUIRE_EQUAL(digis[0].true_hits().size(), 1u);
  const auto& signal = *digis[0].true_hits().begin();
  BOOST_CHECK_EQUAL(signal.arrival_time, (11. + std::sqrt(34.) / v_drift) + 1000. / v_wire);
  BOOST_CHECK_EQUAL(signal.energy, 0.002);
  BOOST_CHECK(std::isfinite(digis[0].tdc()));
}

// A hit with a time that is not a number is dropped; the other hits of the wire are digitized as usual.
BOOST_AUTO_TEST_CASE(nan_time_is_dropped) {
  auto p           = make_process();
  const wire w     = make_wire();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<EDEPHit> hits{make_hit(sand::vec_4d(0., 85., 0., nan), sand::vec_4d(1., 85., 0., nan), 0.001, 1),
                                  make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.002, 2),
                                  make_hit(sand::vec_4d(5., 85., 0., nan), sand::vec_4d(5., 85., 0., nan), 0.003, 3)};

  const auto digis = p->process_hits_for_wire(hits, w);
  BOOST_REQUIRE_EQUAL(digis.size(), 1u);
  BOOST_REQUIRE_EQUAL(digis[0].true_hits().size(), 1u);
  BOOST_CHECK_EQUAL(digis[0].true_hits().begin()->get(), 2u);
  BOOST_CHECK_EQUAL(digis[0].adc(), 0.002);
}

// The arrival that opens a window always belongs to it: one hit gives one digi with one signal, and a zero
// integration time and dead time give one digi per arrival instead of an endless loop.
BOOST_AUTO_TEST_CASE(window_opened_by_a_single_hit) {
  const wire w   = make_wire();
  const auto one = make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.002, 1);
  {
    auto p           = make_process();
    const auto digis = p->process_hits_for_wire({one}, w);
    BOOST_REQUIRE_EQUAL(digis.size(), 1u);
    BOOST_CHECK_EQUAL(digis[0].true_hits().size(), 1u);
    BOOST_CHECK_EQUAL(digis[0].adc(), 0.002);
  }
  {
    auto p = make_process(0., 0.);
    const std::vector<EDEPHit> hits{one,
                                    make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.003, 2),
                                    make_hit(sand::vec_4d(0., 85., 0., 20.), sand::vec_4d(1., 85., 0., 20.), 0.004, 3)};
    const auto digis = p->process_hits_for_wire(hits, w);
    BOOST_REQUIRE_EQUAL(digis.size(), 3u);
    for (const auto& d : digis) {
      BOOST_CHECK_EQUAL(d.true_hits().size(), 1u);
    }
  }
}

FIX_TEST_EXIT
