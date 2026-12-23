#define BOOST_TEST_MODULE kalman_wire
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

// The sandreco data headers first: common/version.h must precede the ufw headers
#include <tracker/wire_hit.h>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/kalman_bridge/kalman_wire.hpp>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <cstddef>
#include <string>
#include <vector>

// sand::tracker::kalman::to_wire_geometry() and make_located_hit() on the drift geometry of the sandreco test data: the
// Kalman wire has the ends of the wire of the geometry, bit for bit; a wire hit has the position of its hit in the
// store, its wire (as a Kalman wire and as the wire of the geometry), the maximum drift radius of the wire, the TDC and
// the crossing interval of the hit, and the place of its wire, field by field, for the first and the last wire of
// every station along z; a hit whose channel is not a wire of the geometry is refused by wire_at().
//
// The context holds the geometry and sand::geoinfo only (the configuration of tracker_test_context.hpp).

namespace {

  namespace kf    = sand::tracker::kalman;
  using wire_type = sand::geoinfo::tracker_info::wire;

  const sand::geoinfo::tracker_info& tracker() {
    static ufw::context ctx;
    static bool const initialized = [] {
      std::string const data_dir = SAND_IMAGE_DATA_DIR;
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{
          {"globals",
           {{"sand::root_tgeomanager",
             {{"geometry", data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root"}}},
            {"sand::geoinfo", sand::test::tracker_geoinfo_config()}}},
          {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx.instance<sand::geoinfo>().tracker();
  }

  /// A hit on wire w with a TDC and a crossing interval of its own: the values only need to be told apart
  sand::tracker::wire_hit hit_on(const wire_type& w, std::size_t digit) {
    double const tdc = 100. + static_cast<double>(digit);
    return sand::tracker::wire_hit(digit, w.daq_channel, tdc, sand::reco::timerange(tdc - 10., tdc - 20., tdc - 5.));
  }

} // namespace

BOOST_AUTO_TEST_CASE(kalman_wire_has_the_ends_of_the_wire) {
  auto const& t = tracker();
  for (std::size_t k = 0; k != t.stations().size(); ++k) {
    for (auto const& w : t.get_station_by_z_order(k)->wires) {
      auto const g = kf::to_wire_geometry(*w);
      BOOST_TEST(g.head().x() == w->head.x());
      BOOST_TEST(g.head().y() == w->head.y());
      BOOST_TEST(g.head().z() == w->head.z());
      BOOST_TEST(g.tail().x() == w->tail.x());
      BOOST_TEST(g.tail().y() == w->tail.y());
      BOOST_TEST(g.tail().z() == w->tail.z());
    }
  }
}

BOOST_AUTO_TEST_CASE(wire_hit_of_a_key) {
  auto const& t = tracker();
  sand::tracker::tracker_hits hits;
  std::vector<const wire_type*> wires;
  for (std::size_t k = 0; k != t.stations().size(); ++k) {
    auto const& s = *t.get_station_by_z_order(k);
    for (const wire_type* w : {s.wires.front().get(), s.wires.back().get()}) {
      hits.push_back(hit_on(*w, wires.size()));
      wires.push_back(w);
    }
  }
  BOOST_TEST_REQUIRE(wires.size() == 2 * t.stations().size());
  for (std::size_t i = 0; i != wires.size(); ++i) {
    auto const& w  = *wires[i];
    auto const& h  = hits[i];
    auto const wh  = kf::make_located_hit(hits.key(i), hits, t);
    auto const g   = kf::to_wire_geometry(w);
    auto const& pl = t.place(w);
    BOOST_TEST(wh.hit == i);
    BOOST_TEST(wh.geometry == &w);
    BOOST_TEST((wh.wire.head() == g.head()));
    BOOST_TEST((wh.wire.tail() == g.tail()));
    BOOST_TEST(wh.max_radius == w.max_radius);
    BOOST_TEST(wh.tdc == h.tdc());
    BOOST_TEST(wh.crossing_interval.earliest() == h.crossing_interval().earliest());
    BOOST_TEST(wh.crossing_interval.best() == h.crossing_interval().best());
    BOOST_TEST(wh.crossing_interval.latest() == h.crossing_interval().latest());
    BOOST_TEST(wh.place.station_index == pl.station_index);
    BOOST_TEST(wh.place.view_index == pl.view_index);
    BOOST_TEST(wh.place.plane_index == pl.plane_index);
    BOOST_TEST(wh.place.plane_along_z == pl.plane_along_z);
    BOOST_TEST(wh.place.wire_index == pl.wire_index);
  }
}

BOOST_AUTO_TEST_CASE(channel_of_no_wire) {
  auto const& t = tracker();
  sand::tracker::tracker_hits hits;
  wire_type none{};
  none.daq_channel.link    = 255;
  none.daq_channel.channel = 0xffffff;
  none.head                = sand::pos_3d(0., 0., 0.);
  none.tail                = sand::pos_3d(1., 0., 0.);
  hits.push_back(hit_on(none, 0));
  BOOST_CHECK_THROW(kf::make_located_hit(hits.key(0), hits, t), ufw::exception);
}

FIX_TEST_EXIT
