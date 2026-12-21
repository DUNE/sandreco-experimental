#include <true_track_filler_details.hpp>

#include <common/sand.h>
#include <common/timerange.h>
#include <edep_reader/EDEPTrajectory.h>
#include <geoinfo/ecal_info.hpp>
#include <geoinfo/geoinfo.hpp>

#include <ufw/utils.hpp>

#include <cmath>
#include <cstdio>
#include <limits>

namespace sand::common::true_track_details {

  namespace {

    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();

    // Two naming conventions coexist for the tracker volumes: the drift one (*DriftModule*, *Mod_*) and the
    // gegede one (s_N_v_M for a view, s_N for a station).
    bool is_layer_token(const std::string& token) {
      if (token.find("DriftModule") != std::string::npos) {
        return true;
      }
      int station = 0;
      int view    = 0;
      return std::sscanf(token.c_str(), "s_%d_v_%d", &station, &view) == 2;
    }

    bool is_module_token(const std::string& token) {
      const bool has_mod         = token.find("Mod") != std::string::npos;
      const bool is_drift_module = token.find("DriftModule") != std::string::npos;
      const bool is_super_module = token.find("SuperMod") != std::string::npos;
      if (has_mod && !is_drift_module && !is_super_module) {
        return true;
      }
      int station = 0;
      int view    = 0;
      if (std::sscanf(token.c_str(), "s_%d_v_%d", &station, &view) == 2) {
        return false;
      }
      return std::sscanf(token.c_str(), "s_%d_", &station) == 1;
    }

    // Splits a geometry path on '/', skipping the empty tokens (the leading slash gives one).
    std::vector<std::string> split_path(const std::string& path) {
      std::vector<std::string> tokens;
      std::size_t start = 0;
      while (start <= path.size()) {
        std::size_t stop = path.find('/', start);
        if (stop == std::string::npos) {
          stop = path.size();
        }
        if (stop > start) {
          tokens.push_back(path.substr(start, stop - start));
        }
        start = stop + 1;
      }
      return tokens;
    }

    // The prefix of the path up to token `last`, included: it identifies the instance of the volume, while the
    // name of the token alone is not unique across the branches of the geometry tree.
    std::string path_prefix(const std::vector<std::string>& tokens, std::size_t last) {
      std::string prefix;
      for (std::size_t i = 0; i <= last; ++i) {
        prefix += "/" + tokens[i];
      }
      return prefix;
    }

    // Layer and module of a hit, with `keys` (tracker_keys or ecal_keys) applied to a geometry path: midpoint first,
    // because a segment merged across a boundary has one end in the wrong volume; then start and stop, if the
    // midpoint is in a structural volume (Mylar, field wire).
    template <typename Keys>
    bool find_keys(const EDEPHit& hit, root_tgeomanager::tgeonav& navigator, Keys&& keys, std::string& layer_key,
                   std::string& module_key) {
      const vec_4d& start                  = hit.GetStart();
      const vec_4d& stop                   = hit.GetStop();
      const std::vector<pos_3d> candidates = {
          pos_3d(0.5 * (start.X() + stop.X()), 0.5 * (start.Y() + stop.Y()), 0.5 * (start.Z() + stop.Z())),
          pos_3d(start.X(), start.Y(), start.Z()), pos_3d(stop.X(), stop.Y(), stop.Z())};
      for (const auto& point : candidates) {
        if (navigator.find_node(point) == nullptr) {
          continue;
        }
        if (keys(navigator.get_path(), layer_key, module_key)) {
          return true;
        }
      }
      return false;
    }

    // Region roots: exact logical-volume names, from region_roots in sand-analyses (src/produce/tree.h), plus
    // STTtracker_PV, the tracker of the STT geometries of sandreco.
    struct region_root {
      const char* volume;
      mc::region_t region;
    };

    const region_root region_roots[] = {
        {"SANDtracker_PV", mc::kTracker},
        {"STTtracker_PV", mc::kTracker},
        {"kloe_calo_volume_PV", mc::kEcal},
        {"GRAIN_lv_PV", mc::kGrain},
        {"KLOEYokeBarrel_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapAL_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapAR_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapBL_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapBR_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapCL_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapCR_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapDL_volume_PV", mc::kYoke},
        {"KLOEYokeEndcapDR_volume_PV", mc::kYoke},
        {"KLOESolenoidCoil_volume_PV", mc::kMagnet},
        {"KLOESolenoidCoilShell_volume_PV", mc::kMagnet},
        {"KLOESolenoidCryostatEndcapL_volume_PV", mc::kMagnet},
        {"KLOESolenoidCryostatEndcapR_volume_PV", mc::kMagnet},
        {"KLOESolenoidCryostatInnerWall_volume_PV", mc::kMagnet},
        {"KLOESolenoidCryostatOuterWall_volume_PV", mc::kMagnet},
        {"volSAND_PV", mc::kSandAir},
        {"MagIntVol_volume_PV", mc::kSandAir},
        {"sand_inner_volume_PV", mc::kSandAir},
        {"volTaggerFar_PV", mc::kPlanes},
        {"volTaggerNear_PV", mc::kPlanes},
        {"volCatcherNear_PV", mc::kPlanes},
        {"volCatcherFar_PV", mc::kPlanes},
        {"volDetEnclosure_PV", mc::kHall},
        {"rockBox_lv_PV", mc::kRock},
    };

    // Node name -> logical-volume name: TGeo names every node "<volume>_<copy number>".
    std::string volume_name(const std::string& node_name) {
      const std::size_t underscore = node_name.rfind('_');
      if (underscore == std::string::npos || underscore + 1 >= node_name.size()) {
        return node_name;
      }
      for (std::size_t i = underscore + 1; i < node_name.size(); ++i) {
        if (node_name[i] < '0' || node_name[i] > '9') {
          return node_name;
        }
      }
      return node_name.substr(0, underscore);
    }

    // Region of the point, found by navigating the geometry. A point outside the world is mc::kOther.
    mc::region_t region_of(const pos_3d& point, root_tgeomanager::tgeonav& navigator) {
      if (navigator.find_node(point) == nullptr) {
        return mc::kOther;
      }
      return classify_path(navigator.get_path());
    }

    // Safeguards of the navigation, the same as in trackerLengthBetween of sand-analyses.
    constexpr int max_steps           = 10000; // cap against an infinite loop
    constexpr double zero_step        = 1e-6;  // step forced when the point is exactly on a boundary [mm]
    constexpr double min_piece_length = 1e-3;  // a shorter piece comes from a point on a boundary [mm]

    // Part of a straight segment that lies in one region.
    struct region_piece {
      double length; //[mm]
      mc::region_t region;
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
        mc::region_t region = mc::kOther;
        if (!navigator.IsOutside()) {
          region = classify_path(navigator.get_path());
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
    // and the momentum are interpolated linearly along the line, and the process is -1: there is no trajectory point.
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
        s.dE         = undefined;
        s.dT         = reco::timerange(0.5 * (time_start + time_end), time_start, time_end);
        s.p_start    = interpolate(from.GetMomentum(), p_toward, fraction_done);
        s.p          = is_last ? to.GetMomentum() : interpolate(from.GetMomentum(), p_toward, fraction_end);
        s.process    = is_last ? to.GetProcess() : -1;
        s.subprocess = is_last ? to.GetSubprocess() : -1;
        s.region     = pieces[i].region;
        segments.push_back(s);

        ds_done += s.ds;
        fraction_done = fraction_end;
      }
      return segments;
    }

    // Summary of the detector of a hit collection; nullptr for a collection that is not tracker, ECAL or GRAIN (e.g.
    // the sensitive volumes of the MPD in the hall of the DRIFT geometries): its hits count only in dE_vis.
    detector_summary* detector_of(hit_summary& summary, subdetector_t component) {
      if (is_tracker(component)) {
        return &summary.tracker;
      }
      if (component == subdetector_t::ECAL) {
        return &summary.ecal;
      }
      if (component == subdetector_t::GRAIN) {
        return &summary.grain;
      }
      return nullptr;
    }

  } // namespace

  mc::region_t classify_path(const std::string& path) {
    const std::vector<std::string> tokens = split_path(path);
    // From the innermost volume (the end of the path) to the outermost: the first region root found decides.
    for (int i = static_cast<int>(tokens.size()) - 1; i >= 0; --i) {
      const std::string volume = volume_name(tokens[i]);
      for (const auto& root : region_roots) {
        if (volume == root.volume) {
          return root.region;
        }
      }
    }
    return mc::kOther;
  }

  bool is_tracker(subdetector_t component) {
    return component == subdetector_t::STT || component == subdetector_t::DRIFT;
  }

  bool tracker_keys(const std::string& path, std::string& layer_key, std::string& module_key) {
    const std::vector<std::string> tokens = split_path(path);

    // From the leaf towards the root: the point can fall in a sub-volume of the view (a wire, the gas), so the
    // first ancestor that is a view is searched; the station is then searched strictly above it.
    int layer_index  = -1;
    int module_index = -1;
    for (int i = static_cast<int>(tokens.size()) - 1; i >= 0; --i) {
      if (layer_index < 0) {
        if (is_layer_token(tokens[i])) {
          layer_index = i;
        }
        continue;
      }
      if (is_module_token(tokens[i])) {
        module_index = i;
        break;
      }
    }
    if (layer_index < 0) {
      return false;
    }

    layer_key = path_prefix(tokens, layer_index);
    if (module_index >= 0) {
      module_key = path_prefix(tokens, module_index);
    } else {
      // no station level: fall back to the view
      module_key = layer_key;
    }
    return true;
  }

  bool ecal_keys(const geoinfo& gi, const std::string& path, std::string& layer_key, std::string& module_key) {
    // Only the active slabs are ECAL planes; checking the name first also keeps ecal_info::id from logging an error
    // for the other volumes.
    if (path.find("ActiveSlab") == std::string::npos) {
      return false;
    }
    try {
      const geo_id id        = gi.ecal().id(geo_path(path.c_str()));
      const auto region      = std::to_string(static_cast<int>(id.ecal.region));
      const auto supermodule = std::to_string(static_cast<int>(id.ecal.supermodule));
      module_key             = region + "/" + supermodule;
      layer_key              = module_key + "/" + std::to_string(static_cast<int>(id.ecal.plane));
    } catch (const std::exception&) {
      return false;
    }
    return true;
  }

  void add_own_hits(const EDEPTrajectory& primary, root_tgeomanager::tgeonav& navigator, const geoinfo& gi,
                    hit_summary& summary) {
    const auto ecal = [&gi](const std::string& path, std::string& layer_key, std::string& module_key) {
      return ecal_keys(gi, path, layer_key, module_key);
    };
    for (const auto& [component, hits] : primary.GetHitMap()) {
      detector_summary* detector = detector_of(summary, component);
      for (const auto& hit : hits) {
        const auto index = static_cast<std::size_t>(hit.GetId());
        if (component == subdetector_t::GRAIN) {
          summary.grain_hits.emplace_back(index);
        } else if (is_tracker(component)) {
          summary.tracker_hits.emplace_back(index);
        } else if (component == subdetector_t::ECAL) {
          summary.ecal_hits.emplace_back(index);
        }

        if (detector == nullptr) {
          continue;
        }
        if (component == subdetector_t::GRAIN) {
          // GRAIN is one volume of LAr: there are no layers or modules to find
          ++detector->n_hits;
          continue;
        }

        std::string layer_key;
        std::string module_key;
        const bool found = is_tracker(component) ? find_keys(hit, navigator, tracker_keys, layer_key, module_key)
                                                 : find_keys(hit, navigator, ecal, layer_key, module_key);
        if (!found) {
          UFW_DEBUG("Hit {} is not inside a layer of its detector: not counted in n_hits.", hit.GetId());
          continue;
        }
        ++detector->n_hits;
        detector->layers.insert(layer_key);
        detector->modules.insert(module_key);
      }
    }
  }

  void add_family_hits(const EDEPTrajectory& trajectory, hit_summary& summary) {
    // The primary is the only trajectory of the family without a parent: the same rule as true_track_filler::run().
    const bool is_primary = trajectory.GetParentId() == -1;
    for (const auto& [component, hits] : trajectory.GetHitMap()) {
      detector_summary* detector = detector_of(summary, component);
      for (const auto& hit : hits) {
        summary.dE_vis += hit.GetEnergyDeposit();
        if (detector != nullptr) {
          (is_primary ? detector->dE_vis_primary : detector->dE_vis_secondary) += hit.GetEnergyDeposit();
        }
      }
      if (detector != nullptr) {
        detector->n_segments += static_cast<int>(hits.size());
      }
    }
    for (const auto& child : trajectory.GetChildrenTrajectories()) {
      add_family_hits(child, summary);
    }
  }

  mc::true_track make_true_track(const EDEPTrajectory& primary, root_tgeomanager::tgeonav& navigator) {
    const vec_4d p0 = primary.GetInitialMomentum();
    const mom_4d p_start(p0.X(), p0.Y(), p0.Z(), p0.T());

    const std::vector<EDEPTrajectoryPoint> points = primary.GetTrajectoryPointsVect();
    if (points.empty()) {
      UFW_WARN("Primary {} (PDG {}) has no trajectory points: begin, end and p_end are undefined.", primary.GetId(),
               primary.GetPDGCode());
      mc::true_track track(vec_4d(undefined, undefined, undefined, undefined));
      track.track_id = primary.GetId();
      track.pdg      = primary.GetPDGCode();
      track.p_start  = p_start;
      track.p_end    = mom_4d(undefined, undefined, undefined, undefined);
      return track;
    }

    mc::true_track track(points.front().GetPosition());
    track.track_id = primary.GetId();
    track.pdg      = primary.GetPDGCode();
    track.p_start  = p_start;

    // Segments from each pair of consecutive trajectory points, in step order: one segment if the straight line
    // between the two points stays in one region of SAND, more if it crosses from one region to another.
    for (std::size_t k = 1; k < points.size(); ++k) {
      const bool killed_at_k =
          k + 1 == points.size() && points[k].GetMomentum().Mag2() == 0 && killed_in_flight(points[k]);
      for (const auto& s : make_segments(points[k - 1], points[k], killed_at_k, navigator)) {
        track.push(s);
      }
    }

    // |p| at the last point is ~0 if the particle stops, the exit momentum if it leaves the world. The mass is the
    // one of the primary, so the energy is consistent with p_start.
    const mom_3d& last_p = points.back().GetMomentum();
    const double mass    = p_start.M();
    const double last_e  = std::sqrt(last_p.Mag2() + mass * mass);
    track.p_end          = mom_4d(last_p.X(), last_p.Y(), last_p.Z(), last_e);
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
    track.dE_vis = summary.dE_vis;

    track.n_tracker_segments       = summary.tracker.n_segments;
    track.n_tracker_hits           = summary.tracker.n_hits;
    track.n_tracker_layers         = static_cast<int>(summary.tracker.layers.size());
    track.n_tracker_modules        = static_cast<int>(summary.tracker.modules.size());
    track.dE_vis_tracker_primary   = summary.tracker.dE_vis_primary;
    track.dE_vis_tracker_secondary = summary.tracker.dE_vis_secondary;

    track.n_ecal_segments       = summary.ecal.n_segments;
    track.n_ecal_hits           = summary.ecal.n_hits;
    track.n_ecal_layers         = static_cast<int>(summary.ecal.layers.size());
    track.n_ecal_modules        = static_cast<int>(summary.ecal.modules.size());
    track.dE_vis_ecal_primary   = summary.ecal.dE_vis_primary;
    track.dE_vis_ecal_secondary = summary.ecal.dE_vis_secondary;

    track.n_grain_segments       = summary.grain.n_segments;
    track.n_grain_hits           = summary.grain.n_hits;
    track.dE_vis_grain_primary   = summary.grain.dE_vis_primary;
    track.dE_vis_grain_secondary = summary.grain.dE_vis_secondary;
  }

} // namespace sand::common::true_track_details
