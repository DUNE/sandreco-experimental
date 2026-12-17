#define BOOST_TEST_MODULE tracker_stations
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// The rules of sand::geoinfo::tracker_info::get_station_by_ID(), stations_along_z(), views() and place() on stations
// and wires built by hand: stations found by ID whatever their position, duplicated IDs, equal z, antiparallel and
// vertical wires, the rounding tolerance of the views, the order of the wire identifiers and the lookups of a station
// or a wire of no tracker. The same interface on the drift, generic drift and
// STT geometries is checked by the geoinfo framework tests (021, 034, 035).
//
// tracker_info reads its path in the loaded geometry when it is built: the geometry of the sandreco data in the image
// (the same file as the framework tests) is loaded, and the hand-made tracker uses the path of the drift tracker.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using sand::geoinfo;
using sand::pos_3d;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  using tracker_info = geoinfo::tracker_info;
  using station      = tracker_info::station;
  using wire         = tracker_info::wire;

  constexpr double deg = M_PI / 180.0;
  constexpr double tol = tracker_info::s_view_angle_tolerance;

  /// The geometry description of the job, with the geometry as a global: one root_tgeomanager for the program.
  const geoinfo& job_geoinfo() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{{"globals", {{"sand::root_tgeomanager", {{"geometry", edep}}}}}, {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    static geoinfo const gi{ufw::config(ufw::json::object())};
    return gi;
  }

  /// A tracker made of the stations given to add(), indexed by done().
  class hand_made_tracker : public tracker_info {
   public:
    hand_made_tracker()
      : tracker_info(job_geoinfo(), sand::geo_path("sand_inner_volume_PV_0/SANDtracker_PV_0/"),
                     ufw::config(ufw::json::object())) {}

    sand::geo_id id(const sand::geo_path&) const override { return {}; }

    sand::geo_path path(sand::geo_id) const override { return {}; }

    /**
     * Adds a station at @p z with ID (daq_link) @p id, by default the number of stations already added, and one wire
     * 1 m long for each angle of @p angles [rad]: the direction of the wire, from head to tail. Returns the wires in
     * order.
     */
    std::vector<const wire*> add(double z, const std::vector<double>& angles, int id = -1) {
      auto stat          = std::make_unique<station>();
      stat->top_north    = pos_3d(-1000., 1000., z);
      stat->top_south    = pos_3d(1000., 1000., z);
      stat->bottom_south = pos_3d(1000., -1000., z);
      stat->bottom_north = pos_3d(-1000., -1000., z);
      stat->daq_link     = static_cast<sand::channel_id::link_t>(id < 0 ? stations().size() : id);
      std::vector<const wire*> out;
      for (std::size_t i = 0; i != angles.size(); ++i) {
        auto w    = std::make_unique<wire>();
        w->parent = stat.get();
        w->head   = pos_3d(0., 10. * i, z);
        w->tail   = w->head + 1000. * sand::dir_3d(std::cos(angles[i]), std::sin(angles[i]), 0.);
        out.push_back(w.get());
        stat->wires.emplace_back(std::move(w));
      }
      add_station(std::move(stat));
      return out;
    }

    void done() { index_stations(); }
  };

  /// The stations of @p t along z, as their station IDs.
  std::vector<std::size_t> ids_along_z(const tracker_info& t) {
    std::vector<std::size_t> ids;
    for (const auto* s : t.stations_along_z()) {
      ids.push_back(s->daq_link);
    }
    return ids;
  }
} // namespace

BOOST_AUTO_TEST_SUITE(stations_along_z)

// The stations are ordered by z; equal z keep the order of stations(), the station ID.
BOOST_AUTO_TEST_CASE(order_by_z_and_ties_by_id) {
  hand_made_tracker t;
  t.add(30., {0.});
  t.add(10., {0.});
  t.add(20., {0.});
  t.add(10., {0.});
  t.done();
  std::vector<std::size_t> const expected = {1, 3, 2, 0};
  auto const ids                          = ids_along_z(t);
  BOOST_CHECK_EQUAL_COLLECTIONS(ids.begin(), ids.end(), expected.begin(), expected.end());
  for (std::size_t k = 0; k != t.stations_along_z().size(); ++k) {
    BOOST_CHECK_EQUAL(t.index_along_z(*t.stations_along_z()[k]), k);
  }
  // with the default IDs, the ID of each station is its position
  for (std::size_t i = 0; i != t.stations().size(); ++i) {
    BOOST_CHECK_EQUAL(t.get_station_by_ID(i), t.stations()[i].get());
    BOOST_CHECK_EQUAL(t.stations()[i]->daq_link, i);
  }
  BOOST_CHECK_THROW(t.get_station_by_ID(t.stations().size()), std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(station_ids)

// The ID of a station is its daq_link, not its position in stations(): stations out of ID order, with gaps, are
// found by ID; an ID of no station throws std::out_of_range.
BOOST_AUTO_TEST_CASE(stations_out_of_id_order) {
  hand_made_tracker t;
  std::vector<int> const ids = {7, 2, 40, 0};
  for (std::size_t i = 0; i != ids.size(); ++i) {
    t.add(10. * i, {0.}, ids[i]);
  }
  t.done();
  for (std::size_t i = 0; i != ids.size(); ++i) {
    BOOST_CHECK_EQUAL(t.get_station_by_ID(ids[i]), t.stations()[i].get());
  }
  for (std::size_t missing : {1, 3, 4, 41}) {
    BOOST_CHECK_THROW(t.get_station_by_ID(missing), std::out_of_range);
  }
}

// Two stations with the same ID are a geometry error: index_stations() throws, naming the ID and both stations.
BOOST_AUTO_TEST_CASE(duplicated_ids) {
  hand_made_tracker t;
  t.add(10., {0.}, 3);
  t.add(20., {0.}, 5);
  t.add(30., {0.}, 3);
  try {
    t.done();
    BOOST_ERROR("index_stations() accepted two stations with ID 3");
  } catch (const std::runtime_error& e) {
    std::string const what = e.what();
    BOOST_CHECK_MESSAGE(what.find("stations 0 (z = 10 mm) and 2 (z = 30 mm)") != std::string::npos, what);
    BOOST_CHECK_MESSAGE(what.find("station ID 3") != std::string::npos, what);
  }
}

// A tracker without stations has nothing along z and no wires.
BOOST_AUTO_TEST_CASE(empty_tracker) {
  hand_made_tracker t;
  t.done();
  BOOST_CHECK(t.stations_along_z().empty());
  BOOST_CHECK_EQUAL(t.wire_count(), 0u);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(views)

// Views ordered by angle; antiparallel wires in one view; directions closer than the tolerance in one view, farther
// in two; the wires of a view in the order of the station; the angle of a view is that of its first wire, folded.
BOOST_AUTO_TEST_CASE(grouping_and_order) {
  hand_made_tracker t;
  auto const w = t.add(0., {5. * deg, 0., -5. * deg, 185. * deg, 0.5 * tol, 2. * tol});
  t.done();
  auto const& views = t.views(*t.stations()[0]);
  BOOST_REQUIRE_EQUAL(views.size(), 4u);
  // -5 deg: the third wire
  BOOST_CHECK_CLOSE_FRACTION(views[0].angle, -5. * deg, 1e-12);
  BOOST_REQUIRE_EQUAL(views[0].wires.size(), 1u);
  BOOST_CHECK_EQUAL(views[0].wires[0], w[2]);
  // 0: the second wire and the one at half the tolerance
  BOOST_CHECK_EQUAL(views[1].angle, w[1]->angle());
  BOOST_REQUIRE_EQUAL(views[1].wires.size(), 2u);
  BOOST_CHECK_EQUAL(views[1].wires[0], w[1]);
  BOOST_CHECK_EQUAL(views[1].wires[1], w[4]);
  // twice the tolerance: a view of its own
  BOOST_CHECK_EQUAL(views[2].angle, w[5]->angle());
  BOOST_REQUIRE_EQUAL(views[2].wires.size(), 1u);
  BOOST_CHECK_EQUAL(views[2].wires[0], w[5]);
  // 5 deg: the first wire and the antiparallel one, at 185 deg
  BOOST_CHECK_EQUAL(views[3].angle, w[0]->angle());
  BOOST_REQUIRE_EQUAL(views[3].wires.size(), 2u);
  BOOST_CHECK_EQUAL(views[3].wires[0], w[0]);
  BOOST_CHECK_EQUAL(views[3].wires[1], w[3]);
  BOOST_CHECK_CLOSE_FRACTION(w[3]->angle(), -175. * deg, 1e-12); // as given by wire::angle(), not folded
  std::vector<std::size_t> const expected_view = {3, 1, 0, 3, 1, 2};
  for (std::size_t i = 0; i != w.size(); ++i) {
    BOOST_CHECK_EQUAL(t.place(*w[i]).view_index, expected_view[i]);
  }
}

// Vertical wires, down and up, are one view: its angle is that of the first wire, pointing down, -pi/2. The wires
// pointing up have angles close to pi/2, the same direction modulo pi.
BOOST_AUTO_TEST_CASE(vertical_wires) {
  hand_made_tracker t;
  auto const w = t.add(0., {-90. * deg, 90. * deg, 90. * deg - 0.5 * tol, 0.});
  t.done();
  auto const& views = t.views(*t.stations()[0]);
  BOOST_REQUIRE_EQUAL(views.size(), 2u);
  BOOST_CHECK_CLOSE_FRACTION(views[0].angle, -M_PI_2, 1e-12);
  BOOST_CHECK(views[0].angle >= -M_PI_2);
  BOOST_CHECK_EQUAL(views[0].wires.size(), 3u);
  BOOST_CHECK_EQUAL(views[1].angle, 0.);
  BOOST_CHECK_EQUAL(views[1].wires.size(), 1u);
  BOOST_CHECK_EQUAL(t.place(*w[3]).view_index, 1u);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(places)

// The identifiers count the wires of the stations along z, each station in the order of its wires.
BOOST_AUTO_TEST_CASE(identifiers_along_z) {
  hand_made_tracker t;
  auto const downstream = t.add(20., {0., 5. * deg, 0.});
  auto const upstream   = t.add(10., {-5. * deg, 0.});
  t.done();
  BOOST_CHECK_EQUAL(t.wire_count(), 5u);
  struct expected_place {
    const wire* w;
    std::size_t station, view, id;
  };
  std::vector<expected_place> const expected = {{upstream[0], 0, 0, 0},
                                                {upstream[1], 0, 1, 1},
                                                {downstream[0], 1, 0, 2},
                                                {downstream[1], 1, 1, 3},
                                                {downstream[2], 1, 0, 4}};
  for (const auto& e : expected) {
    auto const& p = t.place(*e.w);
    BOOST_CHECK_EQUAL(p.station_index, e.station);
    BOOST_CHECK_EQUAL(p.view_index, e.view);
    BOOST_CHECK_EQUAL(p.wire_index, e.id);
  }
}

// A station or a wire of another tracker, or of none, is rejected with std::out_of_range.
BOOST_AUTO_TEST_CASE(foreign_station_and_wire) {
  hand_made_tracker t;
  t.add(0., {0.});
  t.done();
  hand_made_tracker other;
  auto const other_wire = other.add(0., {0.});
  other.done();
  station const none_station{};
  wire const none_wire{};
  BOOST_CHECK_THROW(t.index_along_z(*other.stations()[0]), std::out_of_range);
  BOOST_CHECK_THROW(t.views(*other.stations()[0]), std::out_of_range);
  BOOST_CHECK_THROW(t.place(*other_wire[0]), std::out_of_range);
  BOOST_CHECK_THROW(t.index_along_z(none_station), std::out_of_range);
  BOOST_CHECK_THROW(t.views(none_station), std::out_of_range);
  BOOST_CHECK_THROW(t.place(none_wire), std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
