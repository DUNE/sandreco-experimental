#define BOOST_TEST_MODULE tracker_stations
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <geoinfo/cell.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The rules of sand::geoinfo::tracker_info::get_station_by_ID(), get_station_by_z_order(), views(), planes() and
// place() on stations and wires built by hand: stations found by ID whatever their position, duplicated IDs, shared DAQ
// links, duplicated DAQ channels, equal z, vertical wires, the rounding tolerances of the views and of the planes, the geometry errors (antiparallel wires of a view,
// ends of a wire at different z, a wire without length, planes not separated, stations with planes not in order, a plane
// with two views), the order of the planes along z (get_plane_by_z_order()), the order of the wire identifiers and the
// lookups of a station
// or a wire of no tracker. The same interface on the drift, generic drift and STT geometries is checked by the geoinfo framework tests (021, 034, 035).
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
  constexpr double tol   = tracker_info::s_view_angle_tolerance;
  constexpr double z_tol = tracker_info::s_plane_z_tolerance;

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
     * Adds a station at @p z with ID (supermodule) @p id, by default the number of stations already added, and one wire
     * for each angle of @p angles [rad]: the direction of the wire, from head to tail. The wires are 1 m long, or
     * @p lengths[i] [mm] if given. The ends of the wire i are moved along z by @p dz[i] (head, tail) [mm], if given. Its DAQ
     * channel is @p first_channel + i on the link @p link, by default the station ID. Returns the wires in order.
     */
    std::vector<const wire*> add(double z, const std::vector<double>& angles, int id = -1,
                                 const std::vector<std::pair<double, double>>& dz = {}, int link = -1,
                                 std::size_t first_channel = 0, const std::vector<double>& lengths = {}) {
      auto stat          = std::make_unique<station>();
      stat->top_north    = pos_3d(-1000., 1000., z);
      stat->top_south    = pos_3d(1000., 1000., z);
      stat->bottom_south = pos_3d(1000., -1000., z);
      stat->bottom_north = pos_3d(-1000., -1000., z);
      stat->supermodule  = static_cast<sand::geo_id::supermodule_t>(id < 0 ? stations().size() : id);
      stat->daq_link     = static_cast<sand::channel_id::link_t>(link < 0 ? stat->supermodule : link);
      std::vector<const wire*> out;
      for (std::size_t i = 0; i != angles.size(); ++i) {
        auto w    = std::make_unique<wire>();
        w->parent = stat.get();
        w->head   = pos_3d(0., 10. * i, z);
        double const length = lengths.empty() ? 1000. : lengths.at(i);
        w->tail             = w->head + length * sand::dir_3d(std::cos(angles[i]), std::sin(angles[i]), 0.);
        if (!dz.empty()) {
          w->head.SetZ(z + dz.at(i).first);
          w->tail.SetZ(z + dz.at(i).second);
        }
        w->daq_channel.link    = stat->daq_link;
        w->daq_channel.channel = static_cast<sand::channel_id::channel_t>(first_channel + i);
        out.push_back(w.get());
        stat->cells.emplace_back(std::make_unique<tracker_info::rectangular_cell>(std::move(w), 5., 5.));
      }
      add_station(std::move(stat));
      return out;
    }

    void done() { index_stations(); }
  };

  /// The stations of @p t along z, as their station IDs.
  std::vector<std::size_t> ids_along_z(const tracker_info& t) {
    std::vector<std::size_t> ids;
    for (std::size_t k = 0; k != t.stations().size(); ++k) {
      ids.push_back(t.get_station_by_z_order(k)->supermodule);
    }
    return ids;
  }

  /// Checks that indexing the stations of @p t throws std::runtime_error, with every text of @p texts in its message.
  void check_geometry_error(hand_made_tracker& t, const std::vector<std::string>& texts) {
    try {
      t.done();
      BOOST_ERROR("index_stations() accepted a wrong geometry: " + texts.back());
    } catch (const std::runtime_error& e) {
      std::string const what = e.what();
      for (const auto& text : texts) {
        BOOST_CHECK_MESSAGE(what.find(text) != std::string::npos, "no '" + text + "' in: " + what);
      }
    }
  }
} // namespace

BOOST_AUTO_TEST_SUITE(order_along_z)

// The stations are ordered by z; equal z keep the order of stations(), whatever the station IDs. The wires of two
// stations with equal z are at different z, so that their planes are in order.
BOOST_AUTO_TEST_CASE(order_by_z_and_ties) {
  hand_made_tracker t;
  t.add(30., {0.});
  t.add(10., {0.}, -1, {{-1., -1.}});
  t.add(20., {0.});
  t.add(10., {0.}, -1, {{1., 1.}});
  t.done();
  std::vector<std::size_t> const expected = {1, 3, 2, 0};
  auto const ids                          = ids_along_z(t);
  BOOST_CHECK_EQUAL_COLLECTIONS(ids.begin(), ids.end(), expected.begin(), expected.end());
  for (std::size_t k = 0; k != t.stations().size(); ++k) {
    BOOST_CHECK_EQUAL(t.index_along_z(*t.get_station_by_z_order(k)), k);
  }
  BOOST_CHECK_THROW(t.get_station_by_z_order(t.stations().size()), std::out_of_range);
  hand_made_tracker u;
  u.add(10., {0.}, 9, {{-1., -1.}});
  u.add(10., {0.}, 4, {{1., 1.}});
  u.done();
  BOOST_CHECK_EQUAL(u.get_station_by_z_order(0), u.stations()[0].get());
  BOOST_CHECK_EQUAL(u.get_station_by_z_order(1), u.stations()[1].get());
  // with the default IDs, the ID of each station is its position
  for (std::size_t i = 0; i != t.stations().size(); ++i) {
    BOOST_CHECK_EQUAL(t.get_station_by_ID(i), t.stations()[i].get());
    BOOST_CHECK_EQUAL(t.stations()[i]->supermodule, i);
    BOOST_CHECK_EQUAL(t.stations()[i]->index, i);
  }
  BOOST_CHECK_THROW(t.get_station_by_ID(t.stations().size()), std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(station_ids)

// The ID of a station is its supermodule, not its position in stations(): stations out of ID order, with gaps, are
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

// Stations can share a DAQ link: each one is found by its ID, and each wire by its channel.
BOOST_AUTO_TEST_CASE(shared_daq_link) {
  hand_made_tracker t;
  auto const a = t.add(10., {0., 0.}, 3, {}, 7);
  auto const b = t.add(20., {0., 0.}, 5, {}, 7, 2);
  t.done();
  BOOST_CHECK_EQUAL(t.get_station_by_ID(3), t.stations()[0].get());
  BOOST_CHECK_EQUAL(t.get_station_by_ID(5), t.stations()[1].get());
  BOOST_CHECK_THROW(t.get_station_by_ID(7), std::out_of_range);
  for (const auto* w : {a[0], a[1], b[0], b[1]}) {
    BOOST_CHECK_EQUAL(&t.wire_at(w->daq_channel), w);
  }
}

// Two wires with the same DAQ channel are a geometry error, naming both: in two stations on the same link, and in one
// station. The same channel number on another link is another channel.
BOOST_AUTO_TEST_CASE(duplicated_channels) {
  {
    hand_made_tracker t;
    t.add(10., {0., 0., 0.}, 3, {}, 7);
    t.add(20., {0., 0.}, 5, {}, 7, 2);
    check_geometry_error(t, {"wire 2 (DAQ channel 0x2) of station ID 3 (z = 10 mm)",
                             "wire 0 (DAQ channel 0x2) of station ID 5 (z = 20 mm)", "same DAQ channel, on link 7"});
  }
  {
    hand_made_tracker t;
    auto const w                         = t.add(10., {0., 0.}, 3);
    const_cast<wire*>(w[1])->daq_channel = w[0]->daq_channel;
    check_geometry_error(t, {"wire 0 (DAQ channel 0x0) of station ID 3", "wire 1 (DAQ channel 0x0) of station ID 3",
                             "same DAQ channel"});
  }
  hand_made_tracker t;
  t.add(10., {0.}, 3, {}, 7);
  t.add(20., {0.}, 5, {}, 8);
  BOOST_CHECK_NO_THROW(t.done());
}

// A tracker without stations has nothing along z and no wires.
BOOST_AUTO_TEST_CASE(empty_tracker) {
  hand_made_tracker t;
  t.done();
  BOOST_CHECK(t.stations().empty());
  BOOST_CHECK_THROW(t.get_station_by_z_order(0), std::out_of_range);
  BOOST_CHECK_EQUAL(t.wire_count(), 0u);
  BOOST_CHECK_EQUAL(t.plane_count(), 0u);
  BOOST_CHECK_THROW(t.get_plane_by_z_order(0), std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(views)

// Views ordered by angle; directions closer than the tolerance in one view, farther in two; the wires of a view in the
// order of the station; the angle of a view is that of its first wire, folded.
BOOST_AUTO_TEST_CASE(grouping_and_order) {
  hand_made_tracker t;
  auto const w = t.add(0., {185. * deg, 0., -5. * deg, 185. * deg, 0.5 * tol, 2. * tol}, -1,
                       {{3., 3.}, {1., 1.}, {0., 0.}, {3., 3.}, {1., 1.}, {2., 2.}});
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
  // 185 deg: the first and the fourth wire, folded to 5 deg
  BOOST_CHECK_CLOSE_FRACTION(views[3].angle, 5. * deg, 1e-12);
  BOOST_REQUIRE_EQUAL(views[3].wires.size(), 2u);
  BOOST_CHECK_EQUAL(views[3].wires[0], w[0]);
  BOOST_CHECK_EQUAL(views[3].wires[1], w[3]);
  BOOST_CHECK_CLOSE_FRACTION(w[3]->angle(), -175. * deg, 1e-12); // as given by wire::angle(), not folded
  std::vector<std::size_t> const expected_view = {3, 1, 0, 3, 1, 2};
  for (std::size_t i = 0; i != w.size(); ++i) {
    BOOST_CHECK_EQUAL(t.place(*w[i]).view_index, expected_view[i]);
  }
}

// Wires on both sides of the fold, pointing down: one view, with the orientation of its wires, although their folded
// angles are close to -pi/2 and to pi/2.
BOOST_AUTO_TEST_CASE(vertical_wires) {
  hand_made_tracker t;
  auto const w = t.add(0., {-90. * deg + 0.25 * tol, -90. * deg - 0.25 * tol, 0.}, -1, {{0., 0.}, {0., 0.}, {1., 1.}});
  t.done();
  auto const& views = t.views(*t.stations()[0]);
  BOOST_REQUIRE_EQUAL(views.size(), 2u);
  BOOST_CHECK_EQUAL(views[0].angle, w[0]->angle());
  BOOST_CHECK(views[0].angle >= -M_PI_2);
  BOOST_CHECK_EQUAL(views[0].wires.size(), 2u);
  BOOST_CHECK_EQUAL(views[1].angle, 0.);
  BOOST_CHECK_EQUAL(views[1].wires.size(), 1u);
  BOOST_CHECK_EQUAL(t.place(*w[2]).view_index, 1u);
}

// Antiparallel wires of a view are a geometry error, naming the station and the wire: also for vertical wires.
BOOST_AUTO_TEST_CASE(antiparallel_wires) {
  {
    hand_made_tracker t;
    t.add(10., {0.}, 3);
    t.add(20., {5. * deg, 0., 5. * deg, 185. * deg}, 8);
    check_geometry_error(t, {"station ID 8 (z = 20 mm)", "wire 3 (DAQ channel 0x3)", "antiparallel"});
  }
  {
    hand_made_tracker t;
    t.add(10., {-90. * deg, 90. * deg});
    check_geometry_error(t, {"station ID 0 (z = 10 mm)", "wire 1 (DAQ channel 0x1)", "antiparallel"});
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(planes)

// The planes of a station are ordered by z, whatever the order of the wires; parallel wires at two z are one view and
// two planes; the wires of a plane keep the order of the station; the planes of a station start again from 0.
BOOST_AUTO_TEST_CASE(grouping_and_order) {
  hand_made_tracker t;
  auto const down = t.add(100., {0.});
  auto const w =
      t.add(0., {0., 5. * deg, 0., 5. * deg, 0.}, -1, {{6., 6.}, {-2., -2.}, {-6., -6.}, {-2., -2.}, {6., 6.}});
  t.done();
  auto const& planes = t.planes(*t.stations()[1]);
  BOOST_REQUIRE_EQUAL(planes.size(), 3u);
  std::vector<double> const expected_z                   = {-6., -2., 6.};
  std::vector<std::vector<const wire*>> const expected_w = {{w[2]}, {w[1], w[3]}, {w[0], w[4]}};
  for (std::size_t p = 0; p != planes.size(); ++p) {
    BOOST_CHECK_EQUAL(planes[p].z, expected_z[p]);
    BOOST_CHECK(planes[p].wires == expected_w[p]);
    for (const wire* x : planes[p].wires) {
      BOOST_CHECK_EQUAL(t.place(*x).plane_index, p);
    }
  }
  BOOST_CHECK_EQUAL(t.views(*t.stations()[1]).size(), 2u);
  BOOST_REQUIRE_EQUAL(t.planes(*t.stations()[0]).size(), 1u);
  BOOST_CHECK_EQUAL(t.planes(*t.stations()[0])[0].z, 100.);
  BOOST_CHECK_EQUAL(t.place(*down[0]).plane_index, 0u);
}

// Wires within the tolerance of the first one are one plane, at the smallest z, in the order of the station; a wire
// farther than the tolerance from the last one of a plane is in the next plane.
BOOST_AUTO_TEST_CASE(rounding_of_z) {
  hand_made_tracker t;
  t.add(0., {0., 0., 0., 0.}, -1,
        {{0.5 * z_tol, 0.5 * z_tol}, {0., 0.}, {0.9 * z_tol, 0.9 * z_tol}, {2. * z_tol, 2. * z_tol}});
  t.done();
  auto const& s      = *t.stations()[0];
  auto const& planes = t.planes(s);
  BOOST_REQUIRE_EQUAL(planes.size(), 2u);
  BOOST_CHECK_EQUAL(planes[0].z, 0.);
  BOOST_REQUIRE_EQUAL(planes[0].wires.size(), 3u);
  for (std::size_t i = 0; i != 3; ++i) {
    BOOST_CHECK_EQUAL(planes[0].wires[i], &s.cells[i]->sense_wire());
  }
  BOOST_CHECK_EQUAL(planes[1].z, 2. * z_tol);
}

// Planes not separated: the third wire is beyond the tolerance from the first, not from the second. A long row of
// wires, each close to the previous one, does not drift into one plane.
BOOST_AUTO_TEST_CASE(planes_not_separated) {
  {
    hand_made_tracker t;
    t.add(0., {0., 0., 0.}, 4, {{1.6 * z_tol, 1.6 * z_tol}, {0., 0.}, {0.8 * z_tol, 0.8 * z_tol}});
    check_geometry_error(t, {"station ID 4 (z = 0 mm)", "wire 0 (DAQ channel 0x0)", "not separated"});
  }
  {
    hand_made_tracker t;
    std::vector<std::pair<double, double>> dz;
    for (int i = 0; i != 2000; ++i) {
      dz.emplace_back(0.3 * i * z_tol, 0.3 * i * z_tol);
    }
    t.add(0., std::vector<double>(dz.size(), 0.), 4, dz);
    check_geometry_error(t, {"station ID 4 (z = 0 mm)", "wire 4 (DAQ channel 0x4)", "not separated"});
  }
}

// The planes of a station must all be upstream of those of the next one along z, separated by more than the tolerance
// from its last wire: planes that interleave, that are at the same z or within the tolerance are a geometry error
// naming both stations. A station without wires has no plane and is skipped. Accepted, the planes taken station by
// station along z are in order of z.
BOOST_AUTO_TEST_CASE(planes_in_order_over_the_stations) {
  for (double first : {-12., -10., -10. + 0.9 * z_tol, -10. + 1.5 * z_tol}) {
    hand_made_tracker t;
    t.add(20., {0.}, 8, {{first, first}});
    t.add(15., {}, 5);
    t.add(10., {0., 0., 0.}, 3, {{-5., -5.}, {0., 0.}, {0.8 * z_tol, 0.8 * z_tol}});
    check_geometry_error(t, {"station ID 3 (z = 10 mm)", "station ID 8 (z = 20 mm)", "not in order along z"});
  }
  hand_made_tracker t;
  t.add(20., {0.}, 8, {{-10. + 3. * z_tol, -10. + 3. * z_tol}});
  t.add(15., {}, 5);
  t.add(10., {0., 0., 0.}, 3, {{-5., -5.}, {0., 0.}, {0.8 * z_tol, 0.8 * z_tol}});
  t.done();
  std::vector<double> z;
  for (std::size_t k = 0; k != t.stations().size(); ++k) {
    for (auto const& p : t.planes(*t.get_station_by_z_order(k))) {
      z.push_back(p.z);
    }
  }
  BOOST_REQUIRE_EQUAL(z.size(), 3u);
  BOOST_CHECK_LT(z[0], z[1]);
  BOOST_CHECK_LT(z[1], z[2]);
}

// The positions of the planes along z in the tracker count the planes of the stations along z, whatever the order of
// stations(): get_plane_by_z_order() gives the plane object of planes() of its station, with its position (along_z)
// and the position of its station (station_index); a station without wires has no plane and takes no position; each
// wire has the position of its plane in its place (plane_along_z). Beyond the last plane: std::out_of_range.
BOOST_AUTO_TEST_CASE(planes_along_z) {
  hand_made_tracker t;
  auto const downstream = t.add(20., {0., 5. * deg, 0.}, -1, {{0., 0.}, {1., 1.}, {0., 0.}});
  t.add(15., {});
  auto const upstream = t.add(10., {-5. * deg, 0.}, -1, {{0., 0.}, {1., 1.}});
  t.done();
  BOOST_REQUIRE_EQUAL(t.plane_count(), 4u);
  struct expected_plane {
    double z;
    std::size_t station, local;
    std::vector<const wire*> wires;
  };
  std::vector<expected_plane> const expected = {{10., 0, 0, {upstream[0]}},
                                                {11., 0, 1, {upstream[1]}},
                                                {20., 2, 0, {downstream[0], downstream[2]}},
                                                {21., 2, 1, {downstream[1]}}};
  for (std::size_t i = 0; i != expected.size(); ++i) {
    auto const& e = expected[i];
    auto const* p = t.get_plane_by_z_order(i);
    BOOST_REQUIRE(p != nullptr);
    BOOST_CHECK_EQUAL(p, &t.planes(*t.get_station_by_z_order(e.station))[e.local]);
    BOOST_CHECK_EQUAL(p->z, e.z);
    BOOST_CHECK_EQUAL(p->along_z, i);
    BOOST_CHECK_EQUAL(p->station_index, e.station);
    BOOST_CHECK(p->wires == e.wires);
    for (const wire* w : e.wires) {
      BOOST_CHECK_EQUAL(t.place(*w).plane_along_z, i);
      BOOST_CHECK_EQUAL(t.place(*w).plane_index, e.local);
    }
  }
  BOOST_CHECK_THROW(t.get_plane_by_z_order(4), std::out_of_range);
}

// A plane with wires of more than one view is a geometry error, naming the station and the plane: directions farther
// than the tolerance of the views, however close. Directions within the tolerance are one view, and several planes of
// one view are accepted.
BOOST_AUTO_TEST_CASE(one_view_per_plane) {
  for (double angle : {5. * deg, 2. * tol}) {
    hand_made_tracker t;
    t.add(10., {0.}, 3);
    t.add(20., {0., 0., angle}, 8, {{-5., -5.}, {5., 5.}, {5., 5.}});
    check_geometry_error(t, {"station ID 8 (z = 20 mm)", "plane 1 (z = 25 mm)", "more than one view"});
  }
  hand_made_tracker t;
  t.add(20., {0., 0., 0.5 * tol}, 8, {{-5., -5.}, {5., 5.}, {5., 5.}});
  t.done();
  BOOST_CHECK_EQUAL(t.planes(*t.stations()[0]).size(), 2u);
  BOOST_CHECK_EQUAL(t.views(*t.stations()[0]).size(), 1u);
}

// The two ends of a wire at the same z within the tolerance are accepted, and the wire is at the z of its midpoint;
// beyond it, or with a z that is not finite, they are a geometry error naming the station and the wire.
BOOST_AUTO_TEST_CASE(ends_of_a_wire) {
  {
    hand_made_tracker t;
    t.add(0., {0.}, -1, {{0., 0.5 * z_tol}});
    t.done();
    BOOST_CHECK_EQUAL(t.planes(*t.stations()[0])[0].z, 0.25 * z_tol);
  }
  double const nan = std::numeric_limits<double>::quiet_NaN();
  for (auto const& bad : {std::pair<double, double>{0., 2. * z_tol}, {2. * z_tol, 0.}, {nan, 0.}, {nan, nan}}) {
    hand_made_tracker t;
    t.add(10., {0.}, 3);
    t.add(20., {0., 0., 0.}, 8, {{0., 0.}, bad, {0., 0.}});
    check_geometry_error(t, {"station ID 8 (z = 20 mm)", "wire 1 (DAQ channel 0x1)", "not at the same z"});
  }
}

// A wire has a length in its plane: a direction that is zero in x and y, or NaN, is a geometry error naming the
// station and the wire.
BOOST_AUTO_TEST_CASE(length_of_a_wire) {
  for (double length : {0., std::numeric_limits<double>::quiet_NaN()}) {
    hand_made_tracker t;
    t.add(10., {0.}, 3);
    t.add(20., {0., 0., 0.}, 8, {{0., 0.}, {0., 0.}, {0., 0.}}, -1, 0, {1000., length, 1000.});
    check_geometry_error(t, {"station ID 8 (z = 20 mm)", "wire 1 (DAQ channel 0x1)", "no length"});
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(places)

// The identifiers count the wires of the stations along z, each station in the order of its wires.
BOOST_AUTO_TEST_CASE(identifiers_along_z) {
  hand_made_tracker t;
  auto const downstream = t.add(20., {0., 5. * deg, 0.}, -1, {{0., 0.}, {1., 1.}, {0., 0.}});
  auto const upstream   = t.add(10., {-5. * deg, 0.}, -1, {{0., 0.}, {1., 1.}});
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

// A station or a wire of another tracker, or of none, is rejected with std::out_of_range: also a station that has the
// index and the ID of a station of the tracker, as here.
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
  BOOST_CHECK_THROW(t.planes(*other.stations()[0]), std::out_of_range);
  BOOST_CHECK_THROW(t.planes(none_station), std::out_of_range);
  BOOST_CHECK_THROW(t.place(none_wire), std::out_of_range);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
