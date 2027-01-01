#define BOOST_TEST_MODULE drift_fast_generic_digi
#include <boost/test/included/unit_test.hpp>

#include <processes/drift/fast_generic_digi/drift_fast_generic_digi.hpp>
#include <test_helpers.hpp>

#include <geoinfo/cell.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

// Tests of sand::drift::drift_fast_generic_digi on wires built by hand: no geometry and no event. The same cases as
// drift_fast_digi.test.cpp: the two processes share this code. One station with horizontal wires (the X view): wire
// i lies at y = 90 - 20 i, z = 0, from x = -1000 (head, the readout end) to x = 1000. The cells are 20 mm wide: the
// boundary between wires i and i + 1 is at y = 80 - 20 i.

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
  std::unique_ptr<sand::drift::drift_fast_generic_digi> make_process(double integration_time = 100.0,
                                                                     double dead_time        = 50.0) {
    test_context();
    auto p = std::make_unique<sand::drift::drift_fast_generic_digi>();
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
        st.cells.push_back(std::make_unique<sand::geoinfo::tracker_info::rectangular_cell>(std::move(w), 10., 5.));
      }
    }
    station st;
    sand::geoinfo::tracker_info::wire_list list;
  };

  EDEPHit make_hit(const sand::vec_4d& start, const sand::vec_4d& stop, double energy, int id) {
    return EDEPHit(start, stop, energy, energy, std::sqrt((stop.Vect() - start.Vect()).Mag2()), 1, 0, id);
  }

} // namespace

// A zero-length hit is a point: its closest point is the hit itself, at the mean of its start and stop times.
BOOST_AUTO_TEST_CASE(zero_length_hit_is_a_point) {
  auto p = make_process();
  test_station s(1);
  const sand::vec_4d point(0., 85., 3., 10.);
  const sand::vec_4d later(0., 85., 3., 12.);

  const auto [on_hit, on_wire] = p->closest_points_hit_wire(point, later, v_drift, *s.list[0]);
  BOOST_CHECK_EQUAL(on_hit.X(), 0.);
  BOOST_CHECK_EQUAL(on_hit.Y(), 85.);
  BOOST_CHECK_EQUAL(on_hit.Z(), 3.);
  BOOST_CHECK_EQUAL(on_hit.T(), 11.);
  BOOST_CHECK_EQUAL(on_wire.X(), 0.);
  BOOST_CHECK_EQUAL(on_wire.Y(), 90.);
  // drift over (0, 5, -3)
  BOOST_CHECK_EQUAL(on_wire.T(), 11. + std::sqrt(34.) / v_drift);

  // The digi of a zero-length hit: one signal, at the drift time plus the propagation over 1000 mm to the head.
  const auto digis = p->process_hits_for_wire({make_hit(point, later, 0.002, 7)}, *s.list[0]);
  BOOST_REQUIRE_EQUAL(digis.size(), 1u);
  BOOST_REQUIRE_EQUAL(digis[0].true_hits().size(), 1u);
  const auto& signal = *digis[0].true_hits().begin();
  BOOST_CHECK_EQUAL(signal.arrival_time, (11. + std::sqrt(34.) / v_drift) + 1000. / v_wire);
  BOOST_CHECK_EQUAL(signal.energy, 0.002);
  BOOST_CHECK(std::isfinite(digis[0].tdc()));
}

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

// A hit that ends before the boundary of the next wire leaves an empty segment on that wire: it is not assigned (its
// arrival time was 0/0 and the digitization of the wire never ended). Wire 1 (y = 70) ends at x = 0. The hit runs
// from (100, 62) to (-100, 75): its start is nearest to wire 1 by transverse coordinate, but beyond the end of wire
// 1, so the wire closest to it is wire 2 (y = 50). Both ends are in the cell of wire 1 (y between 60 and 80).
BOOST_AUTO_TEST_CASE(empty_segment_not_assigned) {
  auto p = make_process();
  test_station s(4);
  // shorten wire 1
  const_cast<wire*>(s.list[1])->tail = sand::pos_3d(0., 70., 0.);
  const auto hit = make_hit(sand::vec_4d(100., 62., 0., 0.), sand::vec_4d(-100., 75., 0., 1.), 0.002, 4);

  // the indices of the wires closest to the start (2) and to the stop (1)
  const auto parts = p->split_hit(2, 1, s.list, hit);
  BOOST_REQUIRE_EQUAL(parts.size(), 1u);
  BOOST_REQUIRE(parts.count(s.list[1]) == 1);
  const auto& part = parts.at(s.list[1]);
  BOOST_CHECK_EQUAL(part.GetEnergyDeposit(), 0.002);

  const auto digis = p->process_hits_for_wire({part}, *s.list[1]);
  BOOST_REQUIRE_EQUAL(digis.size(), 1u);
  BOOST_CHECK(std::isfinite(digis[0].tdc()));
}

// A reversed walk (start index larger than stop index) that reaches the last wire of the view: the last segment
// runs from the last boundary to the hit start, the end of the walk. The hit runs from (0, 45) (wire 2, the last)
// to (0, 75) (wire 1): the segments are (0, 75)-(0, 60) on wire 1 and (0, 60)-(0, 45) on wire 2, half the energy each.
BOOST_AUTO_TEST_CASE(reversed_walk_to_the_last_wire) {
  auto p = make_process();
  test_station s(3);
  const auto hit = make_hit(sand::vec_4d(0., 45., 0., 0.), sand::vec_4d(0., 75., 0., 1.), 0.002, 5);

  const auto parts = p->split_hit(2, 1, s.list, hit);
  BOOST_REQUIRE_EQUAL(parts.size(), 2u);
  const auto& on_1 = parts.at(s.list[1]);
  const auto& on_2 = parts.at(s.list[2]);
  BOOST_CHECK_EQUAL(on_1.GetStart().Y(), 75.);
  BOOST_CHECK_EQUAL(on_1.GetStop().Y(), 60.);
  BOOST_CHECK_EQUAL(on_2.GetStart().Y(), 60.);
  BOOST_CHECK_EQUAL(on_2.GetStop().Y(), 45.);
  BOOST_CHECK_EQUAL(on_2.GetStop().T(), 0.);
  BOOST_CHECK_EQUAL(on_1.GetEnergyDeposit(), 0.001);
  BOOST_CHECK_EQUAL(on_2.GetEnergyDeposit(), 0.001);
}

FIX_TEST_EXIT
