#include <mc_truth/mc_truth.hpp>

#include <edep_reader/EDEPTree.h>

#include <TG4Trajectory.h>
#include <TGeoNavigator.h>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace sand::tracker::mc_truth {

  namespace {

    constexpr double nan = std::numeric_limits<double>::quiet_NaN();

    /// Sort key of a time: NaN after every number, so that the comparison is a strict weak ordering
    double time_key(double t) { return std::isnan(t) ? std::numeric_limits<double>::infinity() : t; }

    /// The z of a wire, as sand::tracker::kalman::wire_geometry::z()
    double wire_z(const sand::geoinfo::tracker_info::wire& w) { return 0.5 * (w.head.z() + w.tail.z()); }

    sand::pos_3d position(const EDEPTrajectoryPoint& p) {
      return sand::pos_3d(p.GetPosition().X(), p.GetPosition().Y(), p.GetPosition().Z());
    }

  } // namespace

  const plane_crossing* particle_truth::crossing_at(double z, double time, double tolerance) const {
    const plane_crossing* best = nullptr;
    for (auto const& c : crossings) {
      if (std::abs(c.z - z) > tolerance) {
        continue;
      }
      if (best == nullptr || std::abs(c.t - time) < std::abs(best->t - time)) {
        best = &c;
      }
    }
    return best;
  }

  const particle_truth* event_truth::find(int track_id) const {
    auto const it = std::lower_bound(particles.begin(), particles.end(), track_id,
                                     [](const particle_truth& p, int id) { return p.track_id < id; });
    return it != particles.end() && it->track_id == track_id ? &*it : nullptr;
  }

  std::vector<double> wire_planes(const sand::geoinfo::tracker_info& tracker) {
    std::vector<double> z;
    for (auto const& st : tracker.stations()) {
      for (auto const& w : st->wires) {
        if (std::abs(w->tail.z() - w->head.z()) <= s_plane_tolerance) {
          z.push_back(wire_z(*w));
        }
      }
    }
    std::stable_sort(z.begin(), z.end());
    std::vector<double> planes;
    for (double v : z) {
      if (planes.empty() || v - planes.back() > s_plane_tolerance) {
        planes.push_back(v);
      }
    }
    return planes;
  }

  digit_truth make_digit_truth(const sand::tracker::digi& d, const std::function<int(std::size_t)>& track_of,
                               const std::function<double(std::size_t)>& deposit_time) {
    digit_truth out;
    // The signals are ordered by deposit id: with a strict comparison the lowest id wins among equal times
    const sand::tracker::signal* earliest = nullptr;
    for (auto const& s : d.true_hits()) {
      if (earliest == nullptr || time_key(s.arrival_time) < time_key(earliest->arrival_time)) {
        earliest = &s;
      }
    }
    if (earliest == nullptr) {
      return out;
    }
    out.deposit = earliest->get();
    out.owner   = track_of(out.deposit);
    out.time    = deposit_time(out.deposit);
    std::vector<int> others;
    for (auto const& s : d.true_hits()) {
      int const id = track_of(s.get());
      if (id != no_particle && id != out.owner) {
        others.push_back(id);
      }
    }
    std::sort(others.begin(), others.end());
    others.erase(std::unique(others.begin(), others.end()), others.end());
    if (out.owner != no_particle) {
      out.particles.push_back(out.owner);
    }
    out.particles.insert(out.particles.end(), others.begin(), others.end());
    return out;
  }

  std::vector<std::size_t> order_along_motion(std::vector<std::size_t> digits, const std::vector<digit_truth>& truth) {
    std::sort(digits.begin(), digits.end(), [&truth](std::size_t l, std::size_t r) {
      double const tl = time_key(truth.at(l).time);
      double const tr = time_key(truth.at(r).time);
      return tl < tr || (tl == tr && l < r);
    });
    return digits;
  }

  double time_at_plane(const EDEPHit& deposit, double z) {
    auto const& a   = deposit.GetStart();
    auto const& b   = deposit.GetStop();
    double const dz = b.Z() - a.Z();
    double const f  = dz != 0. ? std::clamp((z - a.Z()) / dz, 0., 1.) : 0.;
    return a.T() + f * (b.T() - a.T());
  }

  bool ends_inelastic(const std::vector<EDEPTrajectoryPoint>& points) {
    return !points.empty() && points.back().GetProcess() == TG4TrajectoryPoint::kProcessHadronic
        && points.back().GetSubprocess() == TG4TrajectoryPoint::kSubtypeHadronInelastic;
  }

  bool ends_at_rest(const std::vector<EDEPTrajectoryPoint>& points) {
    return !points.empty() && points.back().GetMomentum().Mag2() == 0. && !ends_inelastic(points);
  }

  double true_momentum(const std::vector<EDEPTrajectoryPoint>& points, const sand::pos_3d& pos) {
    if (points.empty()) {
      return nan;
    }
    if (points.size() == 1) {
      return std::sqrt(points.front().GetMomentum().Mag2());
    }
    // The chord closest to the position, the first one in step order among equal distances
    std::size_t best = 0;
    double best_u    = 0.;
    double best_d2   = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k + 1 < points.size(); ++k) {
      auto const a     = position(points[k]);
      auto const chord = position(points[k + 1]) - a;
      double const l2  = chord.Mag2();
      double const u   = l2 > 0. ? std::clamp((pos - a).Dot(chord) / l2, 0., 1.) : 0.;
      double const d2  = (a + u * chord - pos).Mag2();
      if (d2 < best_d2) {
        best    = k;
        best_u  = u;
        best_d2 = d2;
      }
    }
    double const pa = std::sqrt(points[best].GetMomentum().Mag2());
    double const pb = std::sqrt(points[best + 1].GetMomentum().Mag2());
    if (best + 2 == points.size() && ends_inelastic(points)) {
      // |p| = 0 at the inelastic interaction is not the momentum the particle had there: extrapolate with the slope
      // d|p|/ds of the previous chord
      double slope = 0.;
      if (best > 0) {
        double const s_prev = std::sqrt((position(points[best]) - position(points[best - 1])).Mag2());
        if (s_prev > 0.) {
          slope = (pa - std::sqrt(points[best - 1].GetMomentum().Mag2())) / s_prev;
        }
      }
      double const s = best_u * std::sqrt((position(points[best + 1]) - position(points[best])).Mag2());
      return pa + slope * s;
    }
    return pa + best_u * (pb - pa);
  }

  std::optional<plane_crossing> state_on_plane(const EDEPHit& deposit, const std::vector<EDEPTrajectoryPoint>& points,
                                               double z, double charge) {
    auto const& a   = deposit.GetStart();
    auto const& b   = deposit.GetStop();
    double const dz = b.Z() - a.Z();
    if (dz == 0.) {
      return std::nullopt;
    }
    double const f = (z - a.Z()) / dz;
    plane_crossing c;
    c.z         = z;
    c.x         = a.X() + f * (b.X() - a.X());
    c.y         = a.Y() + f * (b.Y() - a.Y());
    c.t         = a.T() + f * (b.T() - a.T());
    c.tx        = (b.X() - a.X()) / dz;
    c.ty        = (b.Y() - a.Y()) / dz;
    c.direction = dz > 0. ? +1 : -1;
    c.p         = true_momentum(points, sand::pos_3d(c.x, c.y, z));
    if (!(c.p > 0.)) {
      return std::nullopt;
    }
    c.qop = charge / c.p;
    return c;
  }

  std::vector<plane_crossing> plane_crossings(const std::vector<EDEPHit>& deposits,
                                              const std::vector<EDEPTrajectoryPoint>& points,
                                              const std::vector<double>& planes, double charge) {
    std::vector<plane_crossing> out;
    for (auto const& h : deposits) {
      auto const& a   = h.GetStart();
      auto const& b   = h.GetStop();
      double const dz = b.Z() - a.Z();
      if (dz == 0.) {
        continue;
      }
      // Planes in [a.z, b.z) along the motion of the segment
      double const lo = std::min(a.Z(), b.Z());
      double const hi = std::max(a.Z(), b.Z());
      for (auto it = std::lower_bound(planes.begin(), planes.end(), lo); it != planes.end() && *it <= hi; ++it) {
        double const z = *it;
        if (dz > 0. ? !(z < b.Z()) : !(z > b.Z())) {
          continue;
        }
        if (auto const c = state_on_plane(h, points, z, charge)) {
          out.push_back(*c);
        }
      }
    }
    std::stable_sort(out.begin(), out.end(),
                     [](const plane_crossing& l, const plane_crossing& r) { return time_key(l.t) < time_key(r.t); });
    return out;
  }

  end_volume end_volume_kind(std::string_view path, std::string_view tracker_path) {
    while (!tracker_path.empty() && tracker_path.front() == '/') {
      tracker_path.remove_prefix(1);
    }
    while (!tracker_path.empty() && tracker_path.back() == '/') {
      tracker_path.remove_suffix(1);
    }
    bool inside = false;
    for (auto at = path.find(tracker_path); !tracker_path.empty() && at != std::string_view::npos;
         at      = path.find(tracker_path, at + 1)) {
      auto const end = at + tracker_path.size();
      if ((at == 0 || path[at - 1] == '/') && (end == path.size() || path[end] == '/')) {
        inside = true;
        break;
      }
    }
    if (!inside) {
      return end_volume::outside_tracker;
    }
    auto const slash      = path.find_last_of('/');
    std::string_view leaf = slash == std::string_view::npos ? path : path.substr(slash + 1);
    auto const has        = [leaf](std::string_view s) { return leaf.find(s) != std::string_view::npos; };
    if (has("Target") || has("_t_")) {
      return end_volume::target;
    }
    if (has("DriftModule") || has("_v_")) {
      return end_volume::drift;
    }
    if (has("Straw")) {
      return end_volume::stt;
    }
    return end_volume::other;
  }

  event_truth make_event_truth(const EDEPTree& tree, const sand::tracker::digits& digits, const sand::geoinfo& geo,
                               TGeoNavigator& navigator, const sand::particle_table& table) {
    auto const& tracker = geo.tracker();
    event_truth out;
    auto const track_of = [&tree](std::size_t id) {
      auto const it = tree.GetTrajectoryWithHitId(static_cast<int>(id));
      return it == tree.end() ? no_particle : it->GetId();
    };
    std::map<int, std::vector<std::size_t>> owned;
    out.digits.reserve(digits.size());
    for (std::size_t i = 0; i < digits.size(); ++i) {
      double const z          = wire_z(tracker.wire_at(digits[i].channel()));
      auto const deposit_time = [&tree, z](std::size_t id) {
        auto const* h = tree.GetHit(static_cast<int>(id));
        return h != nullptr ? time_at_plane(*h, z) : nan;
      };
      out.digits.push_back(make_digit_truth(digits[i], track_of, deposit_time));
      if (out.digits.back().owner != no_particle) {
        owned[out.digits.back().owner].push_back(i);
      }
    }

    auto const planes = wire_planes(tracker);
    for (auto& [id, list] : owned) {
      auto const trj = tree.GetTrajectory(id);
      if (trj == tree.end()) {
        continue;
      }
      int const pdg = trj->GetPDGCode();
      if (!table.contains(pdg) || table.charge(pdg) == 0.) {
        UFW_DEBUG("sand::tracker::mc_truth: particle {} (PDG {}) owns {} digits but is not a charged particle of the "
                  "particle table: no truth of its track.",
                  id, pdg, list.size());
        continue;
      }
      particle_truth p;
      p.track_id = id;
      p.pdg      = pdg;
      p.charge   = table.charge(pdg);
      p.digits   = order_along_motion(list, out.digits);

      std::vector<EDEPHit> deposits;
      for (auto c : {sand::subdetector_t::DRIFT, sand::subdetector_t::STT}) {
        auto const it = trj->GetHitMap().find(c);
        if (it != trj->GetHitMap().end()) {
          deposits.insert(deposits.end(), it->second.begin(), it->second.end());
        }
      }
      std::stable_sort(deposits.begin(), deposits.end(),
                       [](const EDEPHit& l, const EDEPHit& r) { return l.GetStart().T() < r.GetStart().T(); });
      auto const points = trj->GetTrajectoryPointsVect();
      p.crossings       = plane_crossings(deposits, points, planes, p.charge);
      p.digit_states.reserve(p.digits.size());
      for (std::size_t i : p.digits) {
        auto const* h = tree.GetHit(static_cast<int>(out.digits[i].deposit));
        p.digit_states.push_back(
            h != nullptr ? state_on_plane(*h, points, wire_z(tracker.wire_at(digits[i].channel())), p.charge)
                         : std::nullopt);
      }
      p.ends_inelastic = ends_inelastic(points);
      p.ends_at_rest   = ends_at_rest(points);
      if (!points.empty()) {
        auto const& end = points.back().GetPosition();
        navigator.FindNode(end.X(), end.Y(), end.Z());
        p.end = end_volume_kind(navigator.GetPath(), tracker.path());
      }
      out.particles.push_back(std::move(p));
    }
    return out;
  }

} // namespace sand::tracker::mc_truth
