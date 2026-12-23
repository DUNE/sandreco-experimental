#include <true_track_filler_details.hpp>

#include <common/sand.h>
#include <common/timerange.h>
#include <edep_reader/EDEPTrajectory.h>
#include <geoinfo/ecal_info.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

#include <TGeoNode.h>
#include <TGeoVolume.h>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <optional>
#include <string_view>

namespace sand::common::true_track_details {

  namespace {

    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();

    // Layer and module of a hit, with `keys` (tracker_layer or ecal_layer) applied to the geometry path of a point:
    // midpoint first, because a segment merged across a boundary has one end in the wrong volume; then start and stop,
    // if the midpoint is in a structural volume (Mylar, field wire).
    template <typename Keys>
    std::optional<layer_module> find_keys(const EDEPHit& hit, root_tgeomanager::tgeonav& navigator, Keys&& keys) {
      const vec_4d& start                  = hit.GetStart();
      const vec_4d& stop                   = hit.GetStop();
      const std::vector<pos_3d> candidates = {
          pos_3d(0.5 * (start.X() + stop.X()), 0.5 * (start.Y() + stop.Y()), 0.5 * (start.Z() + stop.Z())),
          pos_3d(start.X(), start.Y(), start.Z()), pos_3d(stop.X(), stop.Y(), stop.Z())};
      for (const auto& point : candidates) {
        if (navigator.find_node(point) == nullptr) {
          continue;
        }
        if (const auto found = keys(navigator.get_path())) {
          return found;
        }
      }
      return std::nullopt;
    }

    // Region roots: exact names of the TGeoVolumes, from region_roots in sand-analyses (src/produce/tree.h), plus
    // STTtracker_PV, the tracker of the STT geometries of sandreco. The tracker is DRIFT or STT, the key of its hits in
    // the hit map of edep-sim (the generic drift geometries also have DriftVolume hits).
    struct region_root {
      const char* volume;
      subdetector_t region;
    };

    const region_root region_roots[] = {
        {"SANDtracker_PV", DRIFT},
        {"STTtracker_PV", STT},
        {"kloe_calo_volume_PV", ECAL},
        {"GRAIN_lv_PV", GRAIN},
        {"KLOEYokeBarrel_volume_PV", YOKE},
        {"KLOEYokeEndcapAL_volume_PV", YOKE},
        {"KLOEYokeEndcapAR_volume_PV", YOKE},
        {"KLOEYokeEndcapBL_volume_PV", YOKE},
        {"KLOEYokeEndcapBR_volume_PV", YOKE},
        {"KLOEYokeEndcapCL_volume_PV", YOKE},
        {"KLOEYokeEndcapCR_volume_PV", YOKE},
        {"KLOEYokeEndcapDL_volume_PV", YOKE},
        {"KLOEYokeEndcapDR_volume_PV", YOKE},
        {"KLOESolenoidCoil_volume_PV", MAGNET},
        {"KLOESolenoidCoilShell_volume_PV", MAGNET},
        {"KLOESolenoidCryostatEndcapL_volume_PV", MAGNET},
        {"KLOESolenoidCryostatEndcapR_volume_PV", MAGNET},
        {"KLOESolenoidCryostatInnerWall_volume_PV", MAGNET},
        {"KLOESolenoidCryostatOuterWall_volume_PV", MAGNET},
        {"volSAND_PV", SAND_AIR},
        {"MagIntVol_volume_PV", SAND_AIR},
        {"sand_inner_volume_PV", SAND_AIR},
        {"volTaggerFar_PV", PLANES},
        {"volTaggerNear_PV", PLANES},
        {"volCatcherNear_PV", PLANES},
        {"volCatcherFar_PV", PLANES},
        {"volDetEnclosure_PV", HALL},
        {"rockBox_lv_PV", ROCK},
    };

    // Region of the point, found by navigating the geometry. A point outside the world is OTHER.
    subdetector_t region_of(const pos_3d& point, root_tgeomanager::tgeonav& navigator) {
      if (navigator.find_node(point) == nullptr) {
        return OTHER;
      }
      return classify(navigator);
    }

    // Safeguards of the navigation, the same as in trackerLengthBetween of sand-analyses.
    constexpr int max_steps           = 10000; // cap against an infinite loop
    constexpr double zero_step        = 1e-6;  // step forced when the point is exactly on a boundary [mm]
    constexpr double min_piece_length = 1e-3;  // a shorter piece comes from a point on a boundary [mm]

    // Part of a straight segment that lies in one region.
    struct region_piece {
      double length; //[mm]
      subdetector_t region;
    };

    // Walks the straight line from `start` to `stop` with exact geometry navigation, as trackerLengthBetween of
    // sand-analyses does: the navigator gives the distance to the next volume boundary, the region of the current
    // volume is read BEFORE stepping (after Step() the navigator is already in the next volume), and the walk goes
    // on until the line is used up. Consecutive volumes of the same region give one piece.
    std::vector<region_piece> split_by_region(const pos_3d& start, const pos_3d& stop,
                                              root_tgeomanager::tgeonav& navigator) {
      std::vector<region_piece> pieces;
      const dir_3d line   = stop - start;
      const double length = std::sqrt(line.Mag2());
      if (length <= 0) {
        return pieces;
      }

      navigator.set_track(start, line.Unit());
      double done = 0;
      int n_steps = 0;
      while (done < length && n_steps < max_steps) {
        subdetector_t region = OTHER;
        if (!navigator.IsOutside()) {
          region = classify(navigator);
        }

        navigator.FindNextBoundary(length - done);
        double step = navigator.GetStep();
        if (step <= 0) {
          step = zero_step;
          navigator.SetStep(step);
        }
        if (step > length - done) {
          step = length - done;
        }

        if (!pieces.empty() && pieces.back().region == region) {
          pieces.back().length += step;
        } else {
          pieces.push_back({step, region});
        }
        done += step;
        ++n_steps;
        if (done >= length) {
          break;
        }
        navigator.Step();
      }
      if (done < length) {
        UFW_WARN("Region walk stopped after {} steps, {} mm before the end of the segment: the rest goes to the last "
                 "piece.",
                 n_steps, length - done);
        pieces.back().length += length - done;
      }

      // A piece shorter than min_piece_length is a point lying exactly on a boundary, not a real crossing: its length
      // goes to the next piece (to the previous one if it is the last), then neighbours of the same region merge.
      std::vector<region_piece> cleaned;
      double carried = 0;
      for (std::size_t i = 0; i < pieces.size(); ++i) {
        const bool is_last = (i + 1 == pieces.size());
        if (pieces[i].length < min_piece_length && !is_last) {
          carried += pieces[i].length;
          continue;
        }
        region_piece piece = pieces[i];
        piece.length += carried;
        carried = 0;
        if (piece.length < min_piece_length && !cleaned.empty()) {
          cleaned.back().length += piece.length;
          continue;
        }
        if (!cleaned.empty() && cleaned.back().region == piece.region) {
          cleaned.back().length += piece.length;
        } else {
          cleaned.push_back(piece);
        }
      }
      return cleaned;
    }

    // Momentum at a fraction of the way from `a` to `b`: linear interpolation, as momentumAt of sand-analyses.
    mom_3d interpolate(const mom_3d& a, const mom_3d& b, double fraction) { return a + (b - a) * fraction; }

    // Geant4 process type and subtype of the end point of a particle killed in flight (killedInFlight of
    // sand-analyses): hadronic inelastic (type 4, subtype 121) or decay (type 6).
    constexpr int hadronic_process   = 4;
    constexpr int hadronic_inelastic = 121;
    constexpr int decay_process      = 6;

    bool killed_in_flight(const EDEPTrajectoryPoint& point) {
      return (point.GetProcess() == hadronic_process && point.GetSubprocess() == hadronic_inelastic)
          || point.GetProcess() == decay_process;
    }

    // The segments between two consecutive trajectory points. If the straight line between them stays in one region
    // there is one segment; if it crosses from one region to another, it is cut at each crossing. At a cut the time
    // and the momentum are interpolated linearly along the line. A segment has the process of its start point: the one
    // of `from` for the first, -1 for the others, which start at a cut where there is no trajectory point.
    // `killed_at_to`: `to` is the last point of a particle killed in flight, where edep-sim stores |p| = 0 although
    // the particle still had its momentum. The momentum at a cut is then the one of `from`, not an interpolation
    // toward 0 (as momentumAt of sand-analyses); the last piece still ends with the stored momentum of `to`.
    std::vector<mc::true_track::segment> make_segments(const EDEPTrajectoryPoint& from, const EDEPTrajectoryPoint& to,
                                                       bool killed_at_to, root_tgeomanager::tgeonav& navigator) {
      const vec_4d& start = from.GetPosition();
      const vec_4d& stop  = to.GetPosition();
      const pos_3d start_point(start.X(), start.Y(), start.Z());
      const pos_3d stop_point(stop.X(), stop.Y(), stop.Z());
      const dir_3d ds     = stop.Vect() - start.Vect();
      const double length = std::sqrt(ds.Mag2());

      std::vector<region_piece> pieces = split_by_region(start_point, stop_point, navigator);
      if (pieces.empty()) {
        // the two points coincide
        pieces.push_back({0, region_of(start_point, navigator)});
      }

      // momentum toward which the cuts are interpolated
      const mom_3d& p_toward = killed_at_to ? from.GetMomentum() : to.GetMomentum();

      std::vector<mc::true_track::segment> segments;
      double fraction_done = 0; // fraction of the line already used, from the start
      dir_3d ds_done(0, 0, 0);
      for (std::size_t i = 0; i < pieces.size(); ++i) {
        const bool is_last        = (i + 1 == pieces.size());
        const double fraction_end = is_last ? 1.0 : fraction_done + pieces[i].length / length;
        const double time_start   = start.T() + (stop.T() - start.T()) * fraction_done;
        const double time_end     = is_last ? stop.T() : start.T() + (stop.T() - start.T()) * fraction_end;

        mc::true_track::segment s;
        // the last piece takes what is left, so that the pieces add up exactly to the original segment
        s.ds         = is_last ? ds - ds_done : ds * (fraction_end - fraction_done);
        s.sigma_xs   = 0;
        s.q_r        = dir_3d(undefined, undefined, undefined);
        s.dT         = reco::timerange(0.5 * (time_start + time_end), time_start, time_end);
        s.p_start    = interpolate(from.GetMomentum(), p_toward, fraction_done);
        s.p_stop     = is_last ? to.GetMomentum() : interpolate(from.GetMomentum(), p_toward, fraction_end);
        s.process    = i == 0 ? from.GetProcess() : -1;
        s.subprocess = i == 0 ? from.GetSubprocess() : -1;
        s.region     = pieces[i].region;
        segments.push_back(s);

        ds_done += s.ds;
        fraction_done = fraction_end;
      }
      return segments;
    }

    // Summary of the detector of a hit collection: tracker (STT or DRIFT), ECAL, GRAIN, or `other` for the collections
    // that SAND does not know (e.g. the sensitive volumes of the MPD in the hall of the DRIFT geometries).
    detector_summary& detector_of(hit_summary& summary, subdetector_t component) {
      if (is_tracker(component)) {
        return summary.tracker;
      }
      if (component == subdetector_t::ECAL) {
        return summary.ecal;
      }
      if (component == subdetector_t::GRAIN) {
        return summary.grain;
      }
      return summary.other;
    }

    // Energy at momentum `p` for a particle of mass `mass` [MeV].
    double energy(const mom_3d& p, double mass) { return std::sqrt(p.Mag2() + mass * mass); }

    // Adds the energy deposit of each hit of the particle itself, in every hit collection, to the dE_vis of the segment
    // whose time interval contains the time of the midpoint of the hit. The segments are in time order; a hit before
    // the first one or after the last one (rounding of the times) goes to that segment.
    void add_visible_energy(std::vector<mc::true_track::segment>& segments, const EDEPTrajectory& particle) {
      if (segments.empty()) {
        if (!particle.GetHitMap().empty()) {
          UFW_DEBUG("Particle {} has hits but no segments: its visible energy is in no segment.", particle.GetId());
        }
        return;
      }
      const auto ends_before = [](const mc::true_track::segment& s, double t) { return s.dT.latest() < t; };
      for (const auto& [component, hits] : particle.GetHitMap()) {
        for (const auto& hit : hits) {
          const double time = 0.5 * (hit.GetStart().T() + hit.GetStop().T());
          auto it           = std::lower_bound(segments.begin(), segments.end(), time, ends_before);
          if (it == segments.end()) {
            it = std::prev(segments.end());
          }
          it->dE_vis += hit.GetEnergyDeposit();
        }
      }
    }

  } // namespace

  subdetector_t classify(const root_tgeomanager::tgeonav& navigator) {
    // From the current node (the innermost volume) up to the top of the geometry: the first region root decides.
    for (int up = 0; up <= navigator.GetLevel(); ++up) {
      const TGeoNode* node = navigator.GetMother(up);
      if (node == nullptr) {
        continue;
      }
      const std::string_view volume = node->GetVolume()->GetName();
      for (const auto& root : region_roots) {
        if (volume == root.volume) {
          return root.region;
        }
      }
    }
    return OTHER;
  }

  bool is_tracker(subdetector_t component) {
    return component == subdetector_t::STT || component == subdetector_t::DRIFT;
  }

  std::optional<layer_module> tracker_layer(const geoinfo& gi, const geo_path& path) {
    const auto& tracker = gi.tracker();
    // tracker_info::id reads the path below the tracker volume: a point outside it has no layer.
    if (path.find(tracker.path()) == std::string::npos) {
      return std::nullopt;
    }
    // A Mylar foil is not a layer: checking the name first keeps drift_info::id from logging a warning for it, as
    // ecal_layer does for the ECAL. Mylar is where the midpoint of a hit falls before the start or the stop is tried.
    if (path.find("Mylar") != std::string::npos) {
      return std::nullopt;
    }
    // A point in a supermodule but in none of its modules (one volume below the tracker) is not in a layer either:
    // skipping it keeps drift_info::id from logging an error for it.
    const geo_path partial = tracker.partial_path(path, gi);
    if (partial.find('/') == std::string::npos) {
      return std::nullopt;
    }
    geo_id id;
    try {
      id = tracker.id(partial);
    } catch (const std::exception&) {
      // a volume of the tracker that is not a cell or a straw (a target, a frame)
      return std::nullopt;
    }
    const auto supermodule = id.subdetector == STT ? id.stt.supermodule : id.drift.supermodule;
    const auto plane       = id.subdetector == STT ? id.stt.plane : id.drift.plane;
    // drift_info and generic_drift_info give 255 for a Mylar foil or a frame: not a layer
    if (supermodule == 255 || plane == 255) {
      return std::nullopt;
    }
    return layer_module{static_cast<std::uint32_t>(supermodule) << 8 | plane, supermodule};
  }

  std::optional<layer_module> ecal_layer(const geoinfo& gi, const geo_path& path) {
    // Only the active slabs are ECAL planes; checking the name first also keeps ecal_info::id from logging an error
    // for the other volumes.
    if (path.find("ActiveSlab") == std::string::npos) {
      return std::nullopt;
    }
    geo_id id;
    try {
      id = gi.ecal().id(path);
    } catch (const std::exception&) {
      return std::nullopt;
    }
    const std::uint32_t module = static_cast<std::uint32_t>(id.ecal.region) << 8 | id.ecal.supermodule;
    return layer_module{module << 8 | id.ecal.plane, module};
  }

  void add_own_hits(const EDEPTrajectory& particle, root_tgeomanager::tgeonav& navigator, const geoinfo& gi,
                    hit_summary& summary) {
    const auto tracker = [&gi](const geo_path& path) { return tracker_layer(gi, path); };
    const auto ecal    = [&gi](const geo_path& path) { return ecal_layer(gi, path); };
    for (const auto& [component, hits] : particle.GetHitMap()) {
      detector_summary& detector = detector_of(summary, component);
      // GRAIN is one volume of LAr, and the other collections are outside SAND: only the tracker and the ECAL have
      // layers and modules
      const bool has_layers = is_tracker(component) || component == subdetector_t::ECAL;
      for (const auto& hit : hits) {
        const auto index = static_cast<std::size_t>(hit.GetId());
        if (component == subdetector_t::GRAIN) {
          summary.grain_hits.emplace_back(index);
          ++detector.n_hits;
        } else if (is_tracker(component)) {
          summary.tracker_hits.emplace_back(index);
        } else if (component == subdetector_t::ECAL) {
          summary.ecal_hits.emplace_back(index);
        }

        if (!has_layers) {
          continue;
        }
        const auto found = is_tracker(component) ? find_keys(hit, navigator, tracker) : find_keys(hit, navigator, ecal);
        if (!found) {
          UFW_DEBUG("Hit {} is not inside a layer of its detector: not counted in the layers and modules.",
                    hit.GetId());
          continue;
        }
        ++detector.n_hits;
        detector.layers.insert(found->layer);
        detector.modules.insert(found->module);
      }
    }
  }

  void add_family_hits(const EDEPTrajectory& trajectory, hit_summary& summary, bool is_particle) {
    for (const auto& [component, hits] : trajectory.GetHitMap()) {
      detector_summary& detector = detector_of(summary, component);
      double& energy = is_particle ? detector.dE_vis : detector.dE_vis_secondary;
      for (const auto& hit : hits) {
        energy += hit.GetEnergyDeposit();
      }
      detector.n_hits_family += static_cast<int>(hits.size());
    }
    for (const auto& child : trajectory.GetChildrenTrajectories()) {
      add_family_hits(child, summary, false);
    }
  }

  mc::true_track make_true_track(const EDEPTrajectory& particle, root_tgeomanager::tgeonav& navigator) {
    const vec_4d p0 = particle.GetInitialMomentum();
    const mom_4d p_start(p0.X(), p0.Y(), p0.Z(), p0.T());

    const std::vector<EDEPTrajectoryPoint> points = particle.GetTrajectoryPointsVect();
    if (points.empty()) {
      UFW_WARN("Particle {} (PDG {}) has no trajectory points: begin, end and p_end are undefined.", particle.GetId(),
               particle.GetPDGCode());
      mc::true_track track(vec_4d(undefined, undefined, undefined, undefined));
      track.track_id  = particle.GetId();
      track.parent_id = particle.GetParentId();
      track.pdg       = particle.GetPDGCode();
      track.p_start   = p_start;
      track.p_end    = mom_4d(undefined, undefined, undefined, undefined);
      return track;
    }

    mc::true_track track(points.front().GetPosition());
    track.track_id  = particle.GetId();
    track.parent_id = particle.GetParentId();
    track.pdg       = particle.GetPDGCode();
    track.p_start   = p_start;

    // The mass of the particle, for every energy of the track, so that they are consistent with p_start.
    const double mass = p_start.M();

    // Segments from each pair of consecutive trajectory points, in step order: one segment if the straight line
    // between the two points stays in one region of SAND, more if it crosses from one region to another.
    std::vector<mc::true_track::segment> segments;
    for (std::size_t k = 1; k < points.size(); ++k) {
      const bool killed_at_k =
          k + 1 == points.size() && points[k].GetMomentum().Mag2() == 0 && killed_in_flight(points[k]);
      for (auto& s : make_segments(points[k - 1], points[k], killed_at_k, navigator)) {
        s.dE = energy(s.p_start, mass) - energy(s.p_stop, mass);
        segments.push_back(s);
      }
    }
    if (points.size() == 1) {
      // One trajectory point: one segment of zero length at that point, to hold the visible energy of the hits
      segments = make_segments(points.front(), points.front(), false, navigator);
      segments.front().dE = 0;
    }
    add_visible_energy(segments, particle);
    for (const auto& s : segments) {
      track.push(s);
    }

    // |p| at the last point is ~0 if the particle stops, the exit momentum if it leaves the world.
    const mom_3d& last_p = points.back().GetMomentum();
    track.p_end          = mom_4d(last_p.X(), last_p.Y(), last_p.Z(), energy(last_p, mass));
    return track;
  }

  void fill_from_hits(mc::true_track& track, const hit_summary& summary) {
    for (const auto& i : summary.grain_hits) {
      track.push(i);
    }
    for (const auto& i : summary.tracker_hits) {
      track.push(i);
    }
    for (const auto& i : summary.ecal_hits) {
      track.push(i);
    }

    track.n_tracker_hits           = summary.tracker.n_hits;
    track.n_tracker_hits_family    = summary.tracker.n_hits_family;
    track.n_tracker_layers         = static_cast<int>(summary.tracker.layers.size());
    track.n_tracker_modules        = static_cast<int>(summary.tracker.modules.size());
    track.dE_vis_tracker           = summary.tracker.dE_vis;
    track.dE_vis_tracker_secondary = summary.tracker.dE_vis_secondary;

    track.n_ecal_hits           = summary.ecal.n_hits;
    track.n_ecal_hits_family    = summary.ecal.n_hits_family;
    track.n_ecal_layers         = static_cast<int>(summary.ecal.layers.size());
    track.n_ecal_modules        = static_cast<int>(summary.ecal.modules.size());
    track.dE_vis_ecal           = summary.ecal.dE_vis;
    track.dE_vis_ecal_secondary = summary.ecal.dE_vis_secondary;

    track.n_grain_hits           = summary.grain.n_hits;
    track.n_grain_hits_family    = summary.grain.n_hits_family;
    track.dE_vis_grain           = summary.grain.dE_vis;
    track.dE_vis_grain_secondary = summary.grain.dE_vis_secondary;

    // every hit collection, the ones SAND does not know (e.g. the MPD) included
    track.dE_vis = 0;
    for (const detector_summary* detector : {&summary.tracker, &summary.ecal, &summary.grain, &summary.other}) {
      track.dE_vis += detector->dE_vis + detector->dE_vis_secondary;
    }
  }

  void fill_from_segments(mc::true_track& track) {
    // the tracker of the geometry is one of STT and DRIFT: the other has no segments
    track.n_tracker_segments = track.n_segments(subdetector_t::STT) + track.n_segments(subdetector_t::DRIFT);
    track.n_ecal_segments    = track.n_segments(subdetector_t::ECAL);
    track.n_grain_segments   = track.n_segments(subdetector_t::GRAIN);
  }

} // namespace sand::common::true_track_details
