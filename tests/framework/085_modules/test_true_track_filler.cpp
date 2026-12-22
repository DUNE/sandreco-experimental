#include <common/true_track.h>
#include <edep_reader/EDEPTrajectory.h>
#include <edep_reader/edep_reader.hpp>

#include <ufw/factory.hpp>
#include <ufw/process.hpp>
#include <ufw/utils.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <map>
#include <set>
#include <vector>

namespace sand::test {

  /// Checks the physics of the true tracks built by sand::common::true_track_filler, context by context: identity and
  /// momentum of each track against the trajectories and primary particles of TG4Event; start, end, segments and energy
  /// losses against the trajectory points; entry into and exit from every region; hit keys, layer and module counts and
  /// visible energies against the hits of the trajectory. The first failed check stops the job with UFW_ERROR, so the
  /// ctest fails.
  class true_track_filler_test : public ufw::process {
   public:
    true_track_filler_test();
    void run() override;
  };

  true_track_filler_test::true_track_filler_test() : process({{"tracks", "sand::mc::true_tracks"}}, {}) {}

  namespace {

    // Tolerance for a value that is a sum of many terms, or that comes from another copy of the same number: the two
    // agree up to the rounding of the floating point operations.
    constexpr double relative_tolerance = 1e-9;

    bool close(double a, double b) {
      return std::abs(a - b) <= relative_tolerance * std::max({1.0, std::abs(a), std::abs(b)});
    }

    bool close(const vec_4d& a, const vec_4d& b) {
      return close(a.X(), b.X()) && close(a.Y(), b.Y()) && close(a.Z(), b.Z()) && close(a.T(), b.T());
    }

    bool is_finite(const vec_4d& v) {
      return std::isfinite(v.X()) && std::isfinite(v.Y()) && std::isfinite(v.Z()) && std::isfinite(v.T());
    }

    bool is_nan(const vec_4d& v) {
      return std::isnan(v.X()) && std::isnan(v.Y()) && std::isnan(v.Z()) && std::isnan(v.T());
    }

    bool is_tracker(subdetector_t component) {
      return component == subdetector_t::STT || component == subdetector_t::DRIFT;
    }

    // The regions that a segment can lie in: the values of sand::subdetector_t that the filler gives.
    constexpr subdetector_t regions[] = {ECAL, GRAIN, STT, DRIFT, MAGNET, YOKE, SAND_AIR, HALL, ROCK, PLANES, OTHER};

    // The tracker region of the geometry of a track: STT if a segment lies in it, DRIFT otherwise.
    subdetector_t tracker_region(const mc::true_track& track) { return track.n_segments(STT) > 0 ? STT : DRIFT; }

    // The hit keys, the own hits found in a layer and the layer and module counts of a true_track for one detector.
    struct detector_members {
      const char* name;
      std::size_t n_keys;
      int n_hits;
      int n_layers;
      int n_modules;
    };

    // Identity and momentum at the vertex, against the trajectories of TG4Event (one per particle saved by edep-sim)
    // and the primary particles of TG4Event: sources independent of the trajectory tree that the filler reads.
    void check_identity(const mc::true_tracks& tracks, const TG4Event& event) {
      std::map<int, const TG4Trajectory*> trajectories;
      for (const auto& trajectory : event.Trajectories) {
        trajectories[trajectory.GetTrackId()] = &trajectory;
      }
      std::map<int, const TG4PrimaryParticle*> primaries;
      for (const auto& vertex : event.Primaries) {
        for (const auto& particle : vertex.Particles) {
          // a particle that Geant4 did not track has a negative id and no trajectory
          if (particle.GetTrackId() >= 0) {
            primaries[particle.GetTrackId()] = &particle;
          }
        }
      }
      if (tracks.size() != trajectories.size()) {
        UFW_ERROR("{} true tracks for {} edep-sim trajectories.", tracks.size(), trajectories.size());
      }

      std::set<int> seen;
      std::size_t n_primaries = 0;
      for (const auto& track : tracks) {
        if (!seen.insert(track.track_id).second) {
          UFW_ERROR("Track id {} appears twice.", track.track_id);
        }
        const auto it = trajectories.find(track.track_id);
        if (it == trajectories.end()) {
          UFW_ERROR("Track {} (PDG {}) has no edep-sim trajectory.", track.track_id, track.pdg);
        }
        const TG4Trajectory& trajectory = *it->second;
        if (track.pdg != trajectory.GetPDGCode() || track.parent_id != trajectory.GetParentId()) {
          UFW_ERROR("Track {}: PDG {} and parent {}, trajectory PDG {} and parent {}.", track.track_id, track.pdg,
                    track.parent_id, trajectory.GetPDGCode(), trajectory.GetParentId());
        }
        const TLorentzVector& p = trajectory.GetInitialMomentum();
        if (!close(track.p_start.Px(), p.Px()) || !close(track.p_start.Py(), p.Py())
            || !close(track.p_start.Pz(), p.Pz()) || !close(track.p_start.E(), p.E())) {
          UFW_ERROR("Track {}: p_start ({}, {}, {}, {}) MeV, trajectory ({}, {}, {}, {}) MeV.", track.track_id,
                    track.p_start.Px(), track.p_start.Py(), track.p_start.Pz(), track.p_start.E(), p.Px(), p.Py(),
                    p.Pz(), p.E());
        }
        // a primary is a tracked primary particle, with its PDG code
        const auto primary = primaries.find(track.track_id);
        if ((track.parent_id == -1) != (primary != primaries.end())) {
          UFW_ERROR("Track {}: parent {}, but it is{} a primary particle.", track.track_id, track.parent_id,
                    primary == primaries.end() ? " not" : "");
        }
        if (primary != primaries.end()) {
          ++n_primaries;
          if (track.pdg != primary->second->GetPDGCode()) {
            UFW_ERROR("Track {}: PDG {}, primary particle PDG {}.", track.track_id, track.pdg,
                      primary->second->GetPDGCode());
          }
        }
      }
      if (n_primaries != primaries.size()) {
        UFW_ERROR("{} primary tracks for {} tracked primary particles.", n_primaries, primaries.size());
      }
    }

    // Start, end and segments against the trajectory points; length per region; entry into and exit from every region.
    void check_geometry(const mc::true_track& track, const EDEPTrajectory& trajectory) {
      const std::vector<EDEPTrajectoryPoint> points = trajectory.GetTrajectoryPointsVect();
      const auto& segments                          = track.segments();
      if (points.empty()) {
        // the filler leaves such a track undefined: no segments, begin() all NaN
        if (!segments.empty() || !is_nan(track.begin())) {
          UFW_ERROR("Track {}: no trajectory points, but it has segments or a defined begin().", track.track_id);
        }
        return;
      }

      if (!(track.begin() == points.front().GetPosition())) {
        UFW_ERROR("Track {}: begin() is not the first trajectory point.", track.track_id);
      }
      if (!close(track.end(), points.back().GetPosition())) {
        UFW_ERROR("Track {}: end() is not the last trajectory point.", track.track_id);
      }
      if (segments.empty()) {
        return;
      }
      if (!(segments.front().p_start == points.front().GetMomentum())) {
        UFW_ERROR("Track {}: p_start of the first segment is not the momentum of the first point.", track.track_id);
      }
      if (!(segments.back().p_stop == points.back().GetMomentum())) {
        UFW_ERROR("Track {}: p_stop of the last segment is not the momentum of the last point.", track.track_id);
      }

      for (std::size_t k = 0; k < segments.size(); ++k) {
        const auto& s = segments[k];
        if (s.sigma_xs != 0) {
          UFW_ERROR("Track {}, segment {}: sigma_xs = {}, not 0.", track.track_id, k, s.sigma_xs);
        }
        if (!std::isfinite(s.dE) || !(s.dE_vis >= 0)) {
          UFW_ERROR("Track {}, segment {}: dE = {} MeV not finite or dE_vis = {} MeV negative.", track.track_id, k,
                    s.dE, s.dE_vis);
        }
        if (std::find(std::begin(regions), std::end(regions), s.region) == std::end(regions)) {
          UFW_ERROR("Track {}, segment {}: region {} is not a region of the geometry.", track.track_id, k, s.region);
        }
        if (!(s.dT.earliest() <= s.dT.latest())) {
          UFW_ERROR("Track {}, segment {}: time interval [{}, {}] ns is not ordered.", track.track_id, k,
                    s.dT.earliest(), s.dT.latest());
        }
        if (k > 0) {
          const auto& previous = segments[k - 1];
          // each segment starts exactly where the previous one ends
          if (!(s.p_start == previous.p_stop) || s.dT.earliest() != previous.dT.latest()) {
            UFW_ERROR("Track {}, segment {}: momentum or time does not continue from segment {}.", track.track_id, k,
                      k - 1);
          }
        }
        // the process is the one of the start point; -1 when the segment starts at a cut on a region boundary, which
        // is never the first segment, and the region changes across it
        if (s.process == -1 && (k == 0 || segments[k - 1].region == s.region)) {
          UFW_ERROR("Track {}, segment {}: starts at a cut (process -1) without a change of region.", track.track_id,
                    k);
        }
      }

      // the stored segment counts per detector
      if (track.n_tracker_segments != track.n_segments(STT) + track.n_segments(DRIFT)
          || track.n_ecal_segments != track.n_segments(ECAL) || track.n_grain_segments != track.n_segments(GRAIN)) {
        UFW_ERROR("Track {}: n_<detector>_segments {}, {}, {}, not the segments in the tracker, ECAL, GRAIN regions.",
                  track.track_id, track.n_tracker_segments, track.n_ecal_segments, track.n_grain_segments);
      }

      // the energy losses telescope: their sum is the energy at the first point minus the one at the last
      const double mass       = track.p_start.M();
      const auto energy       = [mass](const mom_3d& p) { return std::sqrt(p.Mag2() + mass * mass); };
      const double energy_in  = energy(points.front().GetMomentum());
      const double energy_out = energy_in - energy(points.back().GetMomentum());
      // each difference rounds at the scale of the energy, not of the loss: a fast particle loses little
      const double tolerance = relative_tolerance * static_cast<double>(segments.size()) * std::max(1.0, energy_in);
      if (std::abs(track.dE() - energy_out) > tolerance) {
        UFW_ERROR("Track {}: dE() = {} MeV, the energy at the first point minus the last is {} MeV.", track.track_id,
                  track.dE(), energy_out);
      }

      if (!(track.first_entry(segments.front().region).position == track.begin())) {
        UFW_ERROR("Track {}: the entry into the first region is not begin().", track.track_id);
      }
      if (!(track.last_exit(segments.back().region).position == track.end())) {
        UFW_ERROR("Track {}: the exit from the last region is not end().", track.track_id);
      }
      for (const auto region : regions) {
        const bool enters  = std::any_of(segments.begin(), segments.end(),
                                         [region](const mc::true_track::segment& s) { return s.region == region; });
        const auto entry   = track.first_entry(region);
        const auto leaving = track.last_exit(region);
        if (enters) {
          if (!is_finite(entry.position) || !is_finite(leaving.position)
              || !(entry.position.T() <= leaving.position.T())) {
            UFW_ERROR("Track {}, region {}: entry and exit not finite or not in time order.", track.track_id, region);
          }
        } else if (!is_nan(entry.position) || !is_nan(leaving.position)) {
          UFW_ERROR("Track {}, region {}: the track never enters it, but entry or exit is defined.", track.track_id,
                    region);
        }
      }
    }

    // Hits of one detector, counted here independently of the filler.
    struct detector_hits {
      int n_family     = 0; // hits of the particle and of its descendants
      double own       = 0; //[MeV] hits of the particle itself
      double secondary = 0; //[MeV] hits of its descendants
    };

    // Index of the detector of a hit collection: 0 tracker, 1 ECAL, 2 GRAIN, 3 the collections SAND does not know.
    std::size_t detector_index(subdetector_t component) {
      if (is_tracker(component)) {
        return 0;
      }
      if (component == subdetector_t::ECAL) {
        return 1;
      }
      return component == subdetector_t::GRAIN ? 2 : 3;
    }

    // Adds the hits of `trajectory` and of all its descendants to `detectors`; `is_particle` is true for the particle
    // of the track itself, false for its descendants.
    void add_family_hits(const EDEPTrajectory& trajectory, bool is_particle, std::array<detector_hits, 4>& detectors) {
      for (const auto& [component, hits] : trajectory.GetHitMap()) {
        auto& d = detectors[detector_index(component)];
        d.n_family += static_cast<int>(hits.size());
        for (const auto& hit : hits) {
          (is_particle ? d.own : d.secondary) += hit.GetEnergyDeposit();
        }
      }
      for (const auto& child : trajectory.GetChildrenTrajectories()) {
        add_family_hits(child, false, detectors);
      }
    }

    void check_detector(int track_id, const detector_members& d, std::size_t n_own) {
      if (d.n_keys != n_own) {
        UFW_ERROR("Track {}, {}: {} hit keys, {} hits of the particle itself.", track_id, d.name, d.n_keys, n_own);
      }
      const bool ordered = d.n_modules <= d.n_layers && d.n_layers <= d.n_hits
                        && static_cast<std::size_t>(d.n_hits) <= d.n_keys && (d.n_layers == 0) == (d.n_modules == 0);
      if (!ordered) {
        UFW_ERROR("Track {}, {}: not modules ({}) <= layers ({}) <= hits in a layer ({}) <= keys ({}), layers and "
                  "modules both 0 or both > 0.",
                  track_id, d.name, d.n_modules, d.n_layers, d.n_hits, d.n_keys);
      }
    }

    // Hit keys, layer and module counts and visible energies against the hits of the trajectory of the particle
    // itself and of its descendants.
    void check_hits(const mc::true_track& track, const EDEPTrajectory& trajectory) {
      std::size_t n_tracker = 0;
      std::size_t n_ecal    = 0;
      std::size_t n_grain   = 0;
      double own_energy     = 0; //[MeV] every hit collection, also outside SAND
      for (const auto& [component, hits] : trajectory.GetHitMap()) {
        for (const auto& hit : hits) {
          own_energy += hit.GetEnergyDeposit();
        }
        if (is_tracker(component)) {
          n_tracker += hits.size();
        } else if (component == subdetector_t::ECAL) {
          n_ecal += hits.size();
        } else if (component == subdetector_t::GRAIN) {
          n_grain += hits.size();
        }
      }

      check_detector(track.track_id,
                     {"tracker", track.tracker_hits().size(), track.n_tracker_hits, track.n_tracker_layers,
                      track.n_tracker_modules},
                     n_tracker);
      check_detector(track.track_id,
                     {"ecal", track.ecal_hits().size(), track.n_ecal_hits, track.n_ecal_layers, track.n_ecal_modules},
                     n_ecal);
      check_detector(track.track_id, {"grain", track.grain_hits().size(), track.n_grain_hits, 0, 0}, n_grain);
      // GRAIN has no layers: every own GRAIN hit counts
      if (static_cast<std::size_t>(track.n_grain_hits) != n_grain) {
        UFW_ERROR("Track {}: n_grain_hits = {}, {} GRAIN hits of the particle itself.", track.track_id,
                  track.n_grain_hits, n_grain);
      }

      // every key resolves to a hit of the particle itself
      const auto check_key = [&track](const truth_index& key) {
        if (!key) {
          UFW_ERROR("Track {}: hit key {} does not resolve to a hit.", track.track_id, key.get());
        }
        if (key->GetContrib() != track.track_id) {
          UFW_ERROR("Track {}: hit key {} belongs to track {}.", track.track_id, key.get(), key->GetContrib());
        }
      };
      for (const auto& key : track.tracker_hits()) {
        check_key(key);
      }
      for (const auto& key : track.ecal_hits()) {
        check_key(key);
      }
      for (const auto& key : track.grain_hits()) {
        check_key(key);
      }

      // the segments keep every hit of the particle itself
      const double segments_dE_vis =
          track.accumulate_on_segments([](double a, const auto& s) { return a + s.dE_vis; }, 0.0);
      if (!close(segments_dE_vis, own_energy)) {
        UFW_ERROR("Track {}: the segment dE_vis add up to {} MeV, the hits of the particle itself have {} MeV.",
                  track.track_id, segments_dE_vis, own_energy);
      }
      // hits of the family per detector, walked here independently of the filler
      std::array<detector_hits, 4> walked{};
      add_family_hits(trajectory, true, walked);
      struct members {
        const char* name;
        int n_family;
        double own;
        double secondary;
        std::size_t n_own;
      };
      const members stored[3] = {
          {"tracker", track.n_tracker_hits_family, track.dE_vis_tracker, track.dE_vis_tracker_secondary,
           track.tracker_hits().size()},
          {"ecal", track.n_ecal_hits_family, track.dE_vis_ecal, track.dE_vis_ecal_secondary, track.ecal_hits().size()},
          {"grain", track.n_grain_hits_family, track.dE_vis_grain, track.dE_vis_grain_secondary,
           track.grain_hits().size()},
      };
      for (std::size_t i = 0; i < 3; ++i) {
        const auto& m = stored[i];
        const auto& w = walked[i];
        if (m.n_family != w.n_family || !close(m.own, w.own) || !close(m.secondary, w.secondary)) {
          UFW_ERROR("Track {}, {}: n_hits_family {}, dE_vis {} and secondary {} MeV; the hits walked here give "
                    "{}, {} and {} MeV.",
                    track.track_id, m.name, m.n_family, m.own, m.secondary, w.n_family, w.own, w.secondary);
        }
        // the family includes the particle itself
        if (static_cast<std::size_t>(m.n_family) < m.n_own) {
          UFW_ERROR("Track {}, {}: {} hits in the family, {} of the particle itself.", track.track_id, m.name,
                    m.n_family, m.n_own);
        }
      }
      // dE_vis: the family in every hit collection, the ones SAND does not know included
      double family_energy = 0;
      for (const auto& w : walked) {
        family_energy += w.own + w.secondary;
      }
      if (!close(track.dE_vis, family_energy)) {
        UFW_ERROR("Track {}: dE_vis = {} MeV, the hits of the family walked here have {} MeV.", track.track_id,
                  track.dE_vis, family_energy);
      }
    }

    // A muon with hits in the tracker or in the ECAL must have them found in a layer and must enter the region: this
    // fails on a geometry whose volume names the filler does not know.
    void check_muon(const mc::true_track& track) {
      if (std::abs(track.pdg) != 13) {
        return;
      }
      if (!track.tracker_hits().empty()
          && (track.n_tracker_layers == 0 || !is_finite(track.first_entry(tracker_region(track)).position))) {
        UFW_ERROR("Muon {}: {} tracker hits, but none in a tracker layer or no entry into the tracker.", track.track_id,
                  track.tracker_hits().size());
      }
      if (!track.ecal_hits().empty()
          && (track.n_ecal_layers == 0 || !is_finite(track.first_entry(ECAL).position))) {
        UFW_ERROR("Muon {}: {} ECAL hits, but none in an ECAL plane or no entry into the ECAL.", track.track_id,
                  track.ecal_hits().size());
      }
    }

  } // namespace

  void true_track_filler_test::run() {
    const auto& tracks = get<mc::true_tracks>("tracks");
    const auto& edep   = instance<edep_reader>();

    check_identity(tracks, edep.event());

    std::size_t n_segments = 0;
    for (const auto& track : tracks) {
      const auto trajectory = edep.GetTrajectory(track.track_id);
      if (trajectory == edep.end()) {
        UFW_ERROR("Track {} has no edep-sim trajectory.", track.track_id);
      }
      check_geometry(track, *trajectory);
      check_hits(track, *trajectory);
      check_muon(track);
      n_segments += track.segments().size();
    }

    UFW_INFO("{} true tracks and {} segments: all checks passed.", tracks.size(), n_segments);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::true_track_filler_test)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::true_track_filler_test)
