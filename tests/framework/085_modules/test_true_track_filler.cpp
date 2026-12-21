#include <common/true_track.h>
#include <edep_reader/EDEPTrajectory.h>
#include <edep_reader/edep_reader.hpp>

#include <ufw/factory.hpp>
#include <ufw/process.hpp>
#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <vector>

namespace sand::test {

  /// Checks the physics of the true tracks built by sand::common::true_track_filler, context by context: identity and
  /// momentum of each track against the primary particles of TG4Event; start, end and segments against the trajectory
  /// points; entry into and exit from every region; hit keys, counts and visible energies against the hits of the
  /// trajectory. The first failed check stops the job with UFW_ERROR, so the ctest fails.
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

    // Hits of the particle itself in one detector, counted on its trajectory.
    struct own_hits {
      std::size_t n = 0;
      double energy = 0; //[MeV]
    };

    // The members of a true_track for one detector.
    struct detector_members {
      const char* name;
      std::size_t n_keys;
      int n_segments;
      int n_hits;
      int n_layers;
      int n_modules;
      double dE_vis_primary;   //[MeV]
      double dE_vis_secondary; //[MeV]
      bool has_layers;         // false for GRAIN, one volume of LAr
    };

    // Identity and momentum at the vertex, against the primary particles of TG4Event: a source independent of the
    // trajectory tree that the filler reads.
    void check_primaries(const mc::true_tracks& tracks, const TG4Event& event) {
      std::map<int, const TG4PrimaryParticle*> primaries;
      for (const auto& vertex : event.Primaries) {
        for (const auto& particle : vertex.Particles) {
          // a particle that Geant4 did not track has a negative id and no trajectory
          if (particle.GetTrackId() >= 0) {
            primaries[particle.GetTrackId()] = &particle;
          }
        }
      }
      if (tracks.size() != primaries.size()) {
        UFW_ERROR("{} true tracks for {} tracked primary particles.", tracks.size(), primaries.size());
      }

      std::set<int> seen;
      for (const auto& track : tracks) {
        if (!seen.insert(track.track_id).second) {
          UFW_ERROR("Track id {} appears twice.", track.track_id);
        }
        const auto it = primaries.find(track.track_id);
        if (it == primaries.end()) {
          UFW_ERROR("Track {} (PDG {}) is not a primary particle.", track.track_id, track.pdg);
        }
        const TG4PrimaryParticle& particle = *it->second;
        if (track.pdg != particle.GetPDGCode()) {
          UFW_ERROR("Track {}: PDG {}, primary particle PDG {}.", track.track_id, track.pdg, particle.GetPDGCode());
        }
        const TLorentzVector& p = particle.GetMomentum();
        if (!close(track.p_start.Px(), p.Px()) || !close(track.p_start.Py(), p.Py())
            || !close(track.p_start.Pz(), p.Pz()) || !close(track.p_start.E(), p.E())) {
          UFW_ERROR("Track {}: p_start ({}, {}, {}, {}) MeV, primary particle ({}, {}, {}, {}) MeV.", track.track_id,
                    track.p_start.Px(), track.p_start.Py(), track.p_start.Pz(), track.p_start.E(), p.Px(), p.Py(),
                    p.Pz(), p.E());
        }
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
      if (!(segments.back().p == points.back().GetMomentum())) {
        UFW_ERROR("Track {}: p of the last segment is not the momentum of the last point.", track.track_id);
      }

      for (std::size_t k = 0; k < segments.size(); ++k) {
        const auto& s = segments[k];
        if (s.sigma_xs != 0) {
          UFW_ERROR("Track {}, segment {}: sigma_xs = {}, not 0.", track.track_id, k, s.sigma_xs);
        }
        if (s.region < 0 || s.region >= mc::kNRegions) {
          UFW_ERROR("Track {}, segment {}: region {} is not a code 0-9.", track.track_id, k,
                    static_cast<int>(s.region));
        }
        if (!(s.dT.earliest() <= s.dT.latest())) {
          UFW_ERROR("Track {}, segment {}: time interval [{}, {}] ns is not ordered.", track.track_id, k,
                    s.dT.earliest(), s.dT.latest());
        }
        if (k > 0) {
          const auto& previous = segments[k - 1];
          // each segment starts exactly where the previous one ends
          if (!(s.p_start == previous.p) || s.dT.earliest() != previous.dT.latest()) {
            UFW_ERROR("Track {}, segment {}: momentum or time does not continue from segment {}.", track.track_id, k,
                      k - 1);
          }
        }
        if (s.process == -1) {
          // a cut on a region boundary: never the last segment, and the region changes across it
          if (k + 1 == segments.size() || segments[k + 1].region == s.region) {
            UFW_ERROR("Track {}, segment {}: a cut (process -1) without a change of region.", track.track_id, k);
          }
        }
      }

      double sum_of_regions = 0;
      for (int r = 0; r < mc::kNRegions; ++r) {
        sum_of_regions += track.length(static_cast<mc::region_t>(r));
      }
      if (!close(sum_of_regions, track.length())) {
        UFW_ERROR("Track {}: the lengths per region add up to {} mm, length() is {} mm.", track.track_id,
                  sum_of_regions, track.length());
      }

      if (!(track.first_entry(segments.front().region).position == track.begin())) {
        UFW_ERROR("Track {}: the entry into the first region is not begin().", track.track_id);
      }
      if (!(track.last_exit(segments.back().region).position == track.end())) {
        UFW_ERROR("Track {}: the exit from the last region is not end().", track.track_id);
      }
      for (int r = 0; r < mc::kNRegions; ++r) {
        const auto region  = static_cast<mc::region_t>(r);
        const bool enters  = std::any_of(segments.begin(), segments.end(),
                                         [region](const mc::true_track::segment& s) { return s.region == region; });
        const auto entry   = track.first_entry(region);
        const auto leaving = track.last_exit(region);
        if (enters) {
          if (!is_finite(entry.position) || !is_finite(leaving.position)
              || !(entry.position.T() <= leaving.position.T())) {
            UFW_ERROR("Track {}, region {}: entry and exit not finite or not in time order.", track.track_id, r);
          }
        } else if (!is_nan(entry.position) || !is_nan(leaving.position)) {
          UFW_ERROR("Track {}, region {}: the track never enters it, but entry or exit is defined.", track.track_id, r);
        }
      }
    }

    void check_detector(int track_id, const detector_members& d, const own_hits& own) {
      if (d.n_keys != own.n) {
        UFW_ERROR("Track {}, {}: {} hit keys, {} hits of the particle itself.", track_id, d.name, d.n_keys, own.n);
      }
      if (d.n_keys > static_cast<std::size_t>(d.n_segments)) {
        UFW_ERROR("Track {}, {}: {} hits of the particle itself, but only {} hit segments of its family.", track_id,
                  d.name, d.n_keys, d.n_segments);
      }
      if (d.has_layers) {
        const bool ordered = d.n_modules <= d.n_layers && d.n_layers <= d.n_hits
                          && static_cast<std::size_t>(d.n_hits) <= d.n_keys && (d.n_hits == 0 || d.n_modules > 0);
        if (!ordered) {
          UFW_ERROR("Track {}, {}: not 0 < modules ({}) <= layers ({}) <= hits ({}) <= keys ({}).", track_id, d.name,
                    d.n_modules, d.n_layers, d.n_hits, d.n_keys);
        }
      } else if (static_cast<std::size_t>(d.n_hits) != d.n_keys) {
        UFW_ERROR("Track {}, {}: n_hits = {}, {} hit keys.", track_id, d.name, d.n_hits, d.n_keys);
      }
      if (!close(d.dE_vis_primary, own.energy)) {
        UFW_ERROR("Track {}, {}: dE_vis_primary = {} MeV, the hits of the particle itself have {} MeV.", track_id,
                  d.name, d.dE_vis_primary, own.energy);
      }
      if (!(d.dE_vis_secondary >= 0)) {
        UFW_ERROR("Track {}, {}: dE_vis_secondary = {} MeV.", track_id, d.name, d.dE_vis_secondary);
      }
    }

    // Hit keys, counts and visible energies against the hits of the trajectory of the particle itself.
    void check_hits(const mc::true_track& track, const EDEPTrajectory& trajectory) {
      own_hits tracker;
      own_hits ecal;
      own_hits grain;
      for (const auto& [component, hits] : trajectory.GetHitMap()) {
        own_hits* own = nullptr;
        if (is_tracker(component)) {
          own = &tracker;
        } else if (component == subdetector_t::ECAL) {
          own = &ecal;
        } else if (component == subdetector_t::GRAIN) {
          own = &grain;
        }
        if (own == nullptr) {
          continue;
        }
        for (const auto& hit : hits) {
          ++own->n;
          own->energy += hit.GetEnergyDeposit();
        }
      }

      check_detector(track.track_id,
                     {"tracker", track.tracker_hits().size(), track.n_tracker_segments, track.n_tracker_hits,
                      track.n_tracker_layers, track.n_tracker_modules, track.dE_vis_tracker_primary,
                      track.dE_vis_tracker_secondary, true},
                     tracker);
      check_detector(track.track_id,
                     {"ecal", track.ecal_hits().size(), track.n_ecal_segments, track.n_ecal_hits, track.n_ecal_layers,
                      track.n_ecal_modules, track.dE_vis_ecal_primary, track.dE_vis_ecal_secondary, true},
                     ecal);
      check_detector(track.track_id,
                     {"grain", track.grain_hits().size(), track.n_grain_segments, track.n_grain_hits, 0, 0,
                      track.dE_vis_grain_primary, track.dE_vis_grain_secondary, false},
                     grain);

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

      // dE_vis also counts the sensitive volumes outside tracker, ECAL and GRAIN (D36): it is at least the sum
      const double sum_of_detectors = track.dE_vis_tracker_primary + track.dE_vis_tracker_secondary
                                    + track.dE_vis_ecal_primary + track.dE_vis_ecal_secondary
                                    + track.dE_vis_grain_primary + track.dE_vis_grain_secondary;
      if (!(track.dE_vis >= sum_of_detectors || close(track.dE_vis, sum_of_detectors))) {
        UFW_ERROR("Track {}: dE_vis = {} MeV is smaller than the sum of the detectors, {} MeV.", track.track_id,
                  track.dE_vis, sum_of_detectors);
      }
    }

    // A muon with hits in the tracker or in the ECAL must have them found in a layer and must enter the region: this
    // fails on a geometry whose volume names the filler does not know.
    void check_muon(const mc::true_track& track) {
      if (std::abs(track.pdg) != 13) {
        return;
      }
      if (!track.tracker_hits().empty()
          && (track.n_tracker_hits == 0 || !is_finite(track.first_entry(mc::kTracker).position))) {
        UFW_ERROR("Muon {}: {} tracker hits, but none in a tracker layer or no entry into the tracker.", track.track_id,
                  track.tracker_hits().size());
      }
      if (!track.ecal_hits().empty() && (track.n_ecal_hits == 0 || !is_finite(track.first_entry(mc::kEcal).position))) {
        UFW_ERROR("Muon {}: {} ECAL hits, but none in an ECAL plane or no entry into the ECAL.", track.track_id,
                  track.ecal_hits().size());
      }
    }

  } // namespace

  void true_track_filler_test::run() {
    const auto& tracks = get<mc::true_tracks>("tracks");
    const auto& edep   = instance<edep_reader>();

    check_primaries(tracks, edep.event());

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
