#define BOOST_TEST_MODULE tracker_mc_truth
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <mc_truth/energy_loss.hpp>
#include <mc_truth/mc_truth.hpp>

#include <TG4Trajectory.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <string>
#include <vector>

// The truth helper of the tracker (src/data/tracker/validation/mc_truth) on constructed cases, without geometry and
// without an edep-sim tree: the owner of a digit and the shared digits, the order of the digits along the motion, the
// crossings of the wire planes and the true momentum at an inelastic end. make_event_truth(), which reads the tree and
// the geometry, is exercised by the framework test 506_tracker_ideal_tracks.

using namespace sand::tracker::mc_truth;
namespace tt = boost::test_tools;

namespace {

  constexpr double nan_time = std::numeric_limits<double>::quiet_NaN();

  EDEPTrajectoryPoint point(double x, double y, double z, double p, int process = 2, int subprocess = 2) {
    TG4TrajectoryPoint g;
    g.Position   = TLorentzVector(x, y, z, 0.);
    g.Momentum   = TVector3(0., 0., p); // only |p| is used
    g.Process    = process;
    g.Subprocess = subprocess;
    return EDEPTrajectoryPoint(g);
  }

  EDEPHit deposit(double x0, double y0, double z0, double t0, double x1, double y1, double z1, double t1, int id = 0) {
    return EDEPHit(sand::vec_4d(x0, y0, z0, t0), sand::vec_4d(x1, y1, z1, t1), 0.1, 0.1, 1., 1, 1, id);
  }

  /// A digit with one signal per (deposit id, arrival time)
  sand::tracker::digi make_digi(const std::vector<std::pair<std::size_t, double>>& signals) {
    sand::tracker::digi d(sand::channel_id{}, 100., 1.);
    for (auto const& [id, t] : signals) {
      d.insert(sand::tracker::signal(sand::channel_id{}, sand::truth_index(id), 0.1, t));
    }
    return d;
  }

  /// Track id and time of each deposit id of the digit tests
  std::map<std::size_t, int> const track_of_deposit{{10, 5}, {11, 7}, {12, 5}, {13, 9}};
  int track_of(std::size_t id) {
    auto const it = track_of_deposit.find(id);
    return it == track_of_deposit.end() ? no_particle : it->second;
  }
  double deposit_time(std::size_t id) { return 1000. + static_cast<double>(id); }

  constexpr int hadronic   = TG4TrajectoryPoint::kProcessHadronic;
  constexpr int inelastic  = TG4TrajectoryPoint::kSubtypeHadronInelastic;
  constexpr int decay      = TG4TrajectoryPoint::kProcessDecay;
  constexpr int em         = TG4TrajectoryPoint::kProcessElectromagetic;
  constexpr int ionisation = TG4TrajectoryPoint::kSubtypeEMIonization;

} // namespace

BOOST_AUTO_TEST_SUITE(digits)

// The owner is the particle of the earliest signal, whatever the order of the deposit ids; the digit is shared when
// another particle has a signal in it
BOOST_AUTO_TEST_CASE(owner_and_shared) {
  auto const t = make_digit_truth(make_digi({{10, 30.}, {11, 20.}, {12, 25.}}), track_of, deposit_time);
  BOOST_TEST(t.owner == 7);
  BOOST_TEST(t.deposit == 11u);
  BOOST_TEST(t.time == 1011.);
  BOOST_TEST(t.shared());
  BOOST_TEST(t.particles == (std::vector<int>{7, 5}), tt::per_element());
}

// A digit with the signals of one particle is not shared
BOOST_AUTO_TEST_CASE(one_particle) {
  auto const t = make_digit_truth(make_digi({{12, 40.}, {10, 30.}}), track_of, deposit_time);
  BOOST_TEST(t.owner == 5);
  BOOST_TEST(t.deposit == 10u);
  BOOST_TEST(!t.shared());
  BOOST_TEST(t.particles == (std::vector<int>{5}), tt::per_element());
}

// Equal arrival times: the lowest deposit id; a NaN arrival time is never the earliest
BOOST_AUTO_TEST_CASE(ties_and_nan) {
  auto const tie = make_digit_truth(make_digi({{13, 20.}, {11, 20.}}), track_of, deposit_time);
  BOOST_TEST(tie.owner == 7);
  BOOST_TEST(tie.particles == (std::vector<int>{7, 9}), tt::per_element());
  auto const with_nan = make_digit_truth(make_digi({{11, nan_time}, {13, 50.}}), track_of, deposit_time);
  BOOST_TEST(with_nan.owner == 9);
  BOOST_TEST(with_nan.particles == (std::vector<int>{9, 7}), tt::per_element());
}

// A digit without signals has no owner; a deposit of no known particle gives no owner but keeps the others
BOOST_AUTO_TEST_CASE(no_owner) {
  auto const empty = make_digit_truth(make_digi({}), track_of, deposit_time);
  BOOST_TEST(empty.owner == no_particle);
  BOOST_TEST(empty.deposit == digit_truth::no_deposit);
  BOOST_TEST(std::isnan(empty.time));
  BOOST_TEST(empty.particles.empty());
  auto const unknown = make_digit_truth(make_digi({{99, 10.}, {10, 20.}}), track_of, deposit_time);
  BOOST_TEST(unknown.owner == no_particle);
  BOOST_TEST(unknown.particles == (std::vector<int>{5}), tt::per_element());
}

// Along the motion: by the true time of the deposit, NaN last, equal times by position, whatever the input order
BOOST_AUTO_TEST_CASE(ordering) {
  std::vector<digit_truth> truth(5);
  double const times[] = {5., nan_time, 1., 1., 3.};
  for (std::size_t i = 0; i < truth.size(); ++i) {
    truth[i].time = times[i];
  }
  std::vector<std::size_t> const expected{2, 3, 4, 0, 1};
  BOOST_TEST(order_along_motion({0, 1, 2, 3, 4}, truth) == expected, tt::per_element());
  BOOST_TEST(order_along_motion({4, 3, 2, 1, 0}, truth) == expected, tt::per_element());
  BOOST_TEST(order_along_motion({1, 4, 0}, truth) == (std::vector<std::size_t>{4, 0, 1}), tt::per_element());
}

// The time of a deposit on the plane of a wire: interpolated, clamped to the ends, the start if parallel
BOOST_AUTO_TEST_CASE(time_on_the_plane) {
  auto const d = deposit(0., 0., 0., 10., 0., 0., 10., 20.);
  BOOST_TEST(time_at_plane(d, 5.) == 15.);
  BOOST_TEST(time_at_plane(d, -5.) == 10.);
  BOOST_TEST(time_at_plane(d, 20.) == 20.);
  BOOST_TEST(time_at_plane(deposit(0., 0., 5., 10., 1., 0., 5., 20.), 5.) == 10.);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(trajectory)

// How the trajectory ends: inelastic (|p| = 0, process 4, subtype 121), at rest (|p| = 0 otherwise), decay in flight
BOOST_AUTO_TEST_CASE(ends) {
  std::vector<EDEPTrajectoryPoint> inel{point(0., 0., 0., 300.), point(0., 0., 200., 0., hadronic, inelastic)};
  BOOST_TEST(ends_inelastic(inel));
  BOOST_TEST(!ends_at_rest(inel));
  std::vector<EDEPTrajectoryPoint> rest{point(0., 0., 0., 300.), point(0., 0., 200., 0., em, ionisation)};
  BOOST_TEST(!ends_inelastic(rest));
  BOOST_TEST(ends_at_rest(rest));
  std::vector<EDEPTrajectoryPoint> in_flight{point(0., 0., 0., 300.), point(0., 0., 200., 250., decay, 201)};
  BOOST_TEST(!ends_inelastic(in_flight));
  BOOST_TEST(!ends_at_rest(in_flight));
  BOOST_TEST(!ends_inelastic({}));
  BOOST_TEST(!ends_at_rest({}));
}

// |p| is interpolated on the chord closest to the position; on the last chord of an inelastic end it is extrapolated
// with the slope of the previous chord, not interpolated towards the zero of the last point
BOOST_AUTO_TEST_CASE(inelastic_end) {
  auto const last = [](int process, int subprocess, double p) {
    return std::vector<EDEPTrajectoryPoint>{point(0., 0., 0., 300.), point(0., 0., 100., 280.),
                                            point(0., 0., 200., p, process, subprocess)};
  };
  auto const inel = last(hadronic, inelastic, 0.);
  BOOST_TEST(true_momentum(inel, sand::pos_3d(0., 0., 50.)) == 290.);
  // slope (280 - 300) / 100 per mm, 50 mm after the point of 280 MeV
  BOOST_TEST(true_momentum(inel, sand::pos_3d(0., 0., 150.)) == 270., tt::tolerance(1e-14));
  BOOST_TEST(true_momentum(inel, sand::pos_3d(0., 0., 200.)) == 260., tt::tolerance(1e-14));
  // the same points ending at rest: interpolated towards zero
  BOOST_TEST(true_momentum(last(em, ionisation, 0.), sand::pos_3d(0., 0., 150.)) == 140.);
  // a decay in flight keeps its momentum at the last point: interpolated
  BOOST_TEST(true_momentum(last(decay, 201, 250.), sand::pos_3d(0., 0., 150.)) == 265.);
  // off the trajectory: the projection on the closest chord
  BOOST_TEST(true_momentum(inel, sand::pos_3d(3., -4., 25.)) == 295.);
  // an inelastic end after a single chord: no previous slope, |p| constant
  std::vector<EDEPTrajectoryPoint> const one{point(0., 0., 0., 300.), point(0., 0., 100., 0., hadronic, inelastic)};
  BOOST_TEST(true_momentum(one, sand::pos_3d(0., 0., 60.)) == 300.);
  BOOST_TEST(std::isnan(true_momentum({}, sand::pos_3d(0., 0., 0.))));
  BOOST_TEST(true_momentum({point(0., 0., 0., 123.)}, sand::pos_3d(5., 0., 0.)) == 123.);
}

// The crossings of the planes: interpolated position and time, slopes and direction of the segment, a plane on the
// boundary of two segments crossed once, in time order whatever the order of the deposits
BOOST_AUTO_TEST_CASE(crossings) {
  std::vector<double> const planes{100., 200., 300.};
  std::vector<EDEPTrajectoryPoint> const points{point(0., 0., 0., 300.), point(0., 0., 400., 260.)};
  std::vector<EDEPHit> const deposits{
      deposit(8., 4., 200., 4., 8., 4., 220., 4.5), // starts on the plane 200
      deposit(0., 0., 80., 1., 4., 2., 120., 2.),   // crosses 100 halfway
      deposit(4., 2., 120., 2., 8., 4., 200., 4.),  // ends on the plane 200: not crossed by this one
  };
  auto const c = plane_crossings(deposits, points, planes, -1.);
  BOOST_TEST_REQUIRE(c.size() == 2u);
  BOOST_TEST(c[0].z == 100.);
  BOOST_TEST(c[0].x == 2.);
  BOOST_TEST(c[0].y == 1.);
  BOOST_TEST(c[0].t == 1.5);
  BOOST_TEST(c[0].tx == 0.1, tt::tolerance(1e-15));
  BOOST_TEST(c[0].ty == 0.05, tt::tolerance(1e-15));
  BOOST_TEST(c[0].direction == +1);
  // |p| at the projection of (2, 1, 100) on the chord: a quarter of the way from 300 to 260 MeV
  BOOST_TEST(c[0].p == 290.);
  BOOST_TEST(c[0].qop == -1. / 290.);
  BOOST_TEST(c[1].z == 200.);
  BOOST_TEST(c[1].x == 8.);
  BOOST_TEST(c[1].t == 4.);
}

// A segment going towards -z crosses the planes in (stop, start]; the crossing where the particle is at rest is skipped
BOOST_AUTO_TEST_CASE(backward_and_at_rest) {
  std::vector<double> const planes{100., 200., 300.};
  std::vector<EDEPTrajectoryPoint> const back{point(0., 0., 400., 300.), point(0., 0., 0., 260.)};
  auto const c = plane_crossings({deposit(0., 0., 310., 0., 0., 0., 290., 1.)}, back, planes, 2.);
  BOOST_TEST_REQUIRE(c.size() == 1u);
  BOOST_TEST(c[0].z == 300.);
  BOOST_TEST(c[0].t == 0.5);
  BOOST_TEST(c[0].direction == -1);
  BOOST_TEST(c[0].p == 290.);
  BOOST_TEST(c[0].qop == 2. / 290.);
  BOOST_TEST(plane_crossings({deposit(0., 0., 190., 0., 0., 0., 210., 1.)}, back, {}, 1.).empty());

  std::vector<EDEPTrajectoryPoint> const rest{point(0., 0., 0., 300.), point(0., 0., 300., 0., em, ionisation)};
  auto const r = plane_crossings(
      {deposit(0., 0., 190., 0., 0., 0., 210., 1.), deposit(0., 0., 295., 2., 0., 0., 305., 3.)}, rest, planes, 1.);
  BOOST_TEST_REQUIRE(r.size() == 1u);
  BOOST_TEST(r[0].z == 200.);
  BOOST_TEST(r[0].p == 100., tt::tolerance(1e-14)); // 2/3 of the way from 300 MeV to 0
}

// The state on the plane of a wire from one deposit: on the plane inside it, or the deposit extended to a plane it does
// not reach (a particle that starts or ends in the cell); none for a deposit parallel to the plane or at rest there
BOOST_AUTO_TEST_CASE(state_on_the_plane) {
  std::vector<EDEPTrajectoryPoint> const points{point(0., 0., 0., 300.), point(0., 0., 400., 260.)};
  auto const d  = deposit(0., 0., 80., 1., 4., 2., 120., 2.);
  auto const in = state_on_plane(d, points, 100., 1.);
  BOOST_TEST_REQUIRE(in.has_value());
  BOOST_TEST(in->x == 2.);
  BOOST_TEST(in->t == 1.5);
  BOOST_TEST(in->p == 290.);
  auto const out = state_on_plane(d, points, 140., -1.);
  BOOST_TEST_REQUIRE(out.has_value());
  BOOST_TEST(out->z == 140.);
  BOOST_TEST(out->x == 6.);
  BOOST_TEST(out->y == 3.);
  BOOST_TEST(out->t == 2.5);
  BOOST_TEST(out->tx == 0.1, tt::tolerance(1e-15));
  BOOST_TEST(out->direction == +1);
  BOOST_TEST(out->qop == -1. / out->p);
  BOOST_TEST(!state_on_plane(deposit(0., 0., 100., 1., 5., 0., 100., 2.), points, 100., 1.).has_value());
  std::vector<EDEPTrajectoryPoint> const rest{point(0., 0., 0., 300.), point(0., 0., 300., 0., em, ionisation)};
  BOOST_TEST(!state_on_plane(deposit(0., 0., 290., 1., 0., 0., 300., 2.), rest, 300., 1.).has_value());
}

// The kind of volume of a point from its path, with paths of the drift geometry of the samples: inside the tracker
// envelope wherever the path continues the path of the tracker, whatever the volume
BOOST_AUTO_TEST_CASE(end_volumes) {
  std::string const inner   = "/volWorld_PV_1/rockBox_lv_PV_0/volDetEnclosure_PV_0/volSAND_PV_0/MagIntVol_volume_PV_0/"
                              "sand_inner_volume_PV_0";
  std::string const tracker = inner + "/SANDtracker_PV_0";
  std::string const module  = tracker + "/SuperMod_B_PV_0/C3H6Mod_B_PV_0";
  std::string const cell    = module + "/C3H6DriftChamber_B_PV_0/C3H6DriftModule_0_B_PV_0";
  BOOST_TEST((end_volume_kind(module + "/C3H6Target_B_PV_0", tracker) == end_volume::target));
  BOOST_TEST((end_volume_kind(tracker + "/SuperMod_C_PV_0/CMod_C_PV_0/CTarget_C_PV_0", tracker) == end_volume::target));
  BOOST_TEST((end_volume_kind(cell, tracker) == end_volume::drift));
  BOOST_TEST((end_volume_kind(cell + "/C3H6DriftModule_0_B_Swire_PV_0", tracker) == end_volume::drift));
  BOOST_TEST((end_volume_kind(module + "/C3H6DriftChamber_B_PV_0/C3H6Mylar_B_PV_0", tracker) == end_volume::other));
  BOOST_TEST((end_volume_kind(tracker + "/SuperMod_B_PV_0/Frame_B_PV_0", tracker) == end_volume::other));
  BOOST_TEST((end_volume_kind(tracker + "/Trk_PV_0/FrameTrk_PV_0", tracker) == end_volume::other));
  BOOST_TEST((end_volume_kind(module, tracker) == end_volume::other));
  BOOST_TEST((end_volume_kind(tracker, tracker) == end_volume::other));
  // a straw, and the generic stations: target, view, frame
  BOOST_TEST((end_volume_kind(tracker + "/STT_PV_0/Straw_PV_3", tracker) == end_volume::stt));
  BOOST_TEST((end_volume_kind(tracker + "/s_12_PV_0/s_12_t_C_PV_0", tracker) == end_volume::target));
  BOOST_TEST((end_volume_kind(tracker + "/s_12_PV_0/s_12_ch_PV_0/s_12_v_2_PV_0", tracker) == end_volume::drift));
  BOOST_TEST((end_volume_kind(tracker + "/s_12_PV_0/s_12_fr_PV_0", tracker) == end_volume::other));
  // outside: another volume, a sibling whose name starts with that of the tracker, an empty path of the tracker
  BOOST_TEST((end_volume_kind(inner, tracker) == end_volume::outside_tracker));
  BOOST_TEST((end_volume_kind(inner + "/GRAIN_PV_0/GRAIN_LAr_PV_0", tracker) == end_volume::outside_tracker));
  BOOST_TEST((end_volume_kind(tracker + "1/C3H6Target_B_PV_0", tracker) == end_volume::outside_tracker));
  BOOST_TEST((end_volume_kind(cell, "") == end_volume::outside_tracker));
  // the path of tracker_info, relative to the root of the geometry, with or without the final '/'
  for (std::string const rel :
       {"sand_inner_volume_PV_0/SANDtracker_PV_0", "sand_inner_volume_PV_0/SANDtracker_PV_0/"}) {
    BOOST_TEST((end_volume_kind(module + "/C3H6Target_B_PV_0", rel) == end_volume::target));
    BOOST_TEST((end_volume_kind(tracker, rel) == end_volume::other));
    BOOST_TEST((end_volume_kind(inner, rel) == end_volume::outside_tracker));
    BOOST_TEST((end_volume_kind(tracker + "1/C3H6Target_B_PV_0", rel) == end_volume::outside_tracker));
    BOOST_TEST((end_volume_kind("/x_sand_inner_volume_PV_0/SANDtracker_PV_0", rel) == end_volume::outside_tracker));
  }
}

// A proton that ends at rest in a target stops in the tracker; at rest outside the envelope, or ending inelastic in a
// target, it does not
BOOST_AUTO_TEST_CASE(stop_in_a_target) {
  std::string const tracker = "/volWorld_PV_1/sand_inner_volume_PV_0/SANDtracker_PV_0";
  std::string const target  = tracker + "/SuperMod_A_PV_0/CMod_A_PV_0/CTarget_A_PV_0";
  std::vector<EDEPTrajectoryPoint> const rest{point(0., 0., 0., 300.), point(0., 0., 200., 0., em, ionisation)};
  std::vector<EDEPTrajectoryPoint> const inel{point(0., 0., 0., 300.), point(0., 0., 200., 0., hadronic, inelastic)};

  particle_truth p;
  p.ends_inelastic = ends_inelastic(rest);
  p.ends_at_rest   = ends_at_rest(rest);
  p.end            = end_volume_kind(target, tracker);
  BOOST_TEST((p.end == end_volume::target));
  BOOST_TEST(p.ends_in_tracker());
  BOOST_TEST(p.stops_in_tracker());

  p.end = end_volume_kind("/volWorld_PV_1/sand_inner_volume_PV_0/GRAIN_PV_0", tracker);
  BOOST_TEST(!p.ends_in_tracker());
  BOOST_TEST(!p.stops_in_tracker());

  p.ends_inelastic = ends_inelastic(inel);
  p.ends_at_rest   = ends_at_rest(inel);
  p.end            = end_volume_kind(target, tracker);
  BOOST_TEST(p.ends_in_tracker());
  BOOST_TEST(!p.stops_in_tracker());
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(lookups)

// The crossing of a plane closest in time to a digit, within the plane tolerance; the particles by track id
BOOST_AUTO_TEST_CASE(crossing_and_particle) {
  particle_truth p;
  p.crossings.resize(3);
  p.crossings[0].z = 100.;
  p.crossings[0].t = 1.;
  p.crossings[1].z = 200.;
  p.crossings[1].t = 5.;
  p.crossings[2].z = 100.;
  p.crossings[2].t = 9.;
  BOOST_TEST(p.crossing_at(100., 8.) == &p.crossings[2]);
  BOOST_TEST(p.crossing_at(100. + 0.5 * sand::geoinfo::tracker_info::s_plane_z_tolerance, 0.) == &p.crossings[0]);
  BOOST_TEST(p.crossing_at(100. + 2. * sand::geoinfo::tracker_info::s_plane_z_tolerance, 0.) == nullptr);
  BOOST_TEST(p.crossing_at(150., 5.) == nullptr);

  p.ends_at_rest = true;
  p.end          = end_volume::outside_tracker;
  BOOST_TEST(!p.ends_in_tracker());
  BOOST_TEST(!p.stops_in_tracker());
  p.end = end_volume::drift;
  BOOST_TEST(p.stops_in_tracker());

  event_truth e;
  e.particles.resize(2);
  e.particles[0].track_id = 3;
  e.particles[1].track_id = 8;
  BOOST_TEST(e.find(8) == &e.particles[1]);
  BOOST_TEST(e.find(3) == &e.particles[0]);
  BOOST_TEST(e.find(5) == nullptr);
  BOOST_TEST(e.find(9) == nullptr);
}

// The energy a true particle loses (energy_loss.hpp): the photons of a time window above a threshold, over the energy
// at the start of the window; the fraction of the energy lost between two momenta.
BOOST_AUTO_TEST_CASE(radiated_and_lost_fractions) {
  std::vector<emitted_photon> const photons{{1., 50.}, {2., 9.9}, {3., 10.}, {4., 300.}, {6., 100.}};
  // Window [1, 4] ns, threshold 10 MeV: 50 + 10 + 300
  BOOST_TEST(radiated_fraction(photons, 1., 4., 10., 1000.) == 0.36, tt::tolerance(1e-12));
  BOOST_TEST(radiated_fraction(photons, 1., 4., 0., 1000.) == 0.3699, tt::tolerance(1e-12));
  BOOST_TEST(radiated_fraction(photons, 4.5, 5., 10., 1000.) == 0.);
  BOOST_TEST(std::isnan(radiated_fraction(photons, 1., 4., 10., 0.)));
  BOOST_TEST(std::isnan(radiated_fraction(photons, std::nan(""), 4., 10., 1000.)));

  double const me = 0.51099891;
  BOOST_TEST(energy_loss_fraction(1000., 400., me)
                 == (std::hypot(1000., me) - std::hypot(400., me)) / std::hypot(1000., me),
             tt::tolerance(1e-14));
  BOOST_TEST(energy_loss_fraction(500., 500., 105.66) == 0.);
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
