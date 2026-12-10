#define BOOST_TEST_MODULE drift_fast_digi
#include <boost/test/included/unit_test.hpp>

#include <processes/drift/fast_digi/drift_fast_digi.hpp>
#include <test_helpers.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

// Tests of sand::drift::drift_fast_digi on wires built by hand: no geometry and no event. One station with horizontal
// wires (the X view): wire i lies at y = 90 - 20 i, z = 0, from x = -1000 (head, the readout end) to x = 1000. The
// cells are 20 mm wide: the boundary between wires i and i + 1 is at y = 80 - 20 i.

namespace {

  using wire    = sand::geoinfo::tracker_info::wire;
  using station = sand::geoinfo::tracker_info::station;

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
  std::unique_ptr<sand::drift::drift_fast_digi> make_process(double integration_time = 100.0, double dead_time = 50.0) {
    test_context();
    auto p = std::make_unique<sand::drift::drift_fast_digi>();
    ufw::config cfg;
    cfg["drift_velocity"]   = v_drift;
    cfg["wire_velocity"]    = v_wire;
    cfg["sigma_tdc"]        = 3.5;
    cfg["integration_time"] = integration_time;
    cfg["dead_time"]        = dead_time;
    p->configure(cfg);
    return p;
  }

  /// A station 2000 mm wide and 200 mm high centred on the origin, with @p n horizontal wires.
  struct test_station {
    explicit test_station(std::size_t n, double last_tail_x = 1000.0) {
      st.top_north    = sand::pos_3d(-1000., 100., 0.);
      st.top_south    = sand::pos_3d(1000., 100., 0.);
      st.bottom_south = sand::pos_3d(1000., -100., 0.);
      st.bottom_north = sand::pos_3d(-1000., -100., 0.);
      for (std::size_t i = 0; i < n; ++i) {
        auto w                 = std::make_unique<wire>();
        w->parent              = &st;
        w->head                = sand::pos_3d(-1000., 90. - 20. * i, 0.);
        w->tail                = sand::pos_3d(i + 1 == n ? last_tail_x : 1000., 90. - 20. * i, 0.);
        w->max_radius          = std::hypot(10., 5.);
        w->daq_channel.channel = static_cast<uint32_t>(i);
        list.push_back(w.get());
        st.wires.push_back(std::move(w));
      }
    }
    station st;
    sand::geoinfo::tracker_info::wire_list list;
  };

  EDEPHit make_hit(const sand::vec_4d& start, const sand::vec_4d& stop, double energy, int id) {
    return EDEPHit(start, stop, energy, energy, std::sqrt((stop.Vect() - start.Vect()).Mag2()), 1, 0, id);
  }

} // namespace

// A hit with a time that is not a number is dropped; the other hits of the wire are digitized as usual.
BOOST_AUTO_TEST_CASE(nan_time_is_dropped) {
  auto p = make_process();
  test_station s(1);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<EDEPHit> hits{make_hit(sand::vec_4d(0., 85., 0., nan), sand::vec_4d(1., 85., 0., nan), 0.001, 1),
                                  make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.002, 2),
                                  make_hit(sand::vec_4d(5., 85., 0., nan), sand::vec_4d(5., 85., 0., nan), 0.003, 3)};

  const auto digis = p->process_hits_for_wire(hits, *s.list[0]);
  BOOST_REQUIRE_EQUAL(digis.size(), 1u);
  BOOST_REQUIRE_EQUAL(digis[0].true_hits().size(), 1u);
  BOOST_CHECK_EQUAL(digis[0].true_hits().begin()->get(), 2u);
  BOOST_CHECK_EQUAL(digis[0].adc(), 0.002);
}

// The arrival that opens a window always belongs to it: one hit gives one digi with one signal, and a zero
// integration time and dead time give one digi per arrival instead of an endless loop.
BOOST_AUTO_TEST_CASE(window_opened_by_a_single_hit) {
  test_station s(1);
  const auto one = make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.002, 1);
  {
    auto p           = make_process();
    const auto digis = p->process_hits_for_wire({one}, *s.list[0]);
    BOOST_REQUIRE_EQUAL(digis.size(), 1u);
    BOOST_CHECK_EQUAL(digis[0].true_hits().size(), 1u);
    BOOST_CHECK_EQUAL(digis[0].adc(), 0.002);
  }
  {
    auto p = make_process(0., 0.);
    const std::vector<EDEPHit> hits{one,
                                    make_hit(sand::vec_4d(0., 85., 0., 10.), sand::vec_4d(1., 85., 0., 10.), 0.003, 2),
                                    make_hit(sand::vec_4d(0., 85., 0., 20.), sand::vec_4d(1., 85., 0., 20.), 0.004, 3)};
    const auto digis = p->process_hits_for_wire(hits, *s.list[0]);
    BOOST_REQUIRE_EQUAL(digis.size(), 3u);
    for (const auto& d : digis) {
      BOOST_CHECK_EQUAL(d.true_hits().size(), 1u);
    }
  }
}

FIX_TEST_EXIT
