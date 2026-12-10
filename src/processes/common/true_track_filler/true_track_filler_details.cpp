#include <true_track_filler_details.hpp>

#include <common/sand.h>
#include <common/timerange.h>
#include <edep_reader/EDEPTrajectory.h>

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

    // Layer and module of a tracker hit: midpoint first, because a segment merged across a boundary has one end in
    // the wrong volume; then start and stop, if the midpoint is in a structural volume (Mylar, field wire).
    bool find_tracker_keys(const EDEPHit& hit, root_tgeomanager::tgeonav& navigator, std::string& layer_key,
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
        if (tracker_keys(navigator.get_path(), layer_key, module_key)) {
          return true;
        }
      }
      return false;
    }

  } // namespace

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

  void add_own_hits(const EDEPTrajectory& primary, root_tgeomanager::tgeonav& navigator, hit_summary& summary) {
    for (const auto& [component, hits] : primary.GetHitMap()) {
      for (const auto& hit : hits) {
        const auto index = static_cast<std::size_t>(hit.GetId());
        if (component == subdetector_t::GRAIN) {
          summary.grain_hits.emplace_back(index);
        } else if (is_tracker(component)) {
          summary.tracker_hits.emplace_back(index);
        } else if (component == subdetector_t::ECAL) {
          summary.ecal_hits.emplace_back(index);
        }

        if (!is_tracker(component)) {
          continue;
        }
        summary.dE_primaries += hit.GetEnergyDeposit();

        std::string layer_key;
        std::string module_key;
        if (!find_tracker_keys(hit, navigator, layer_key, module_key)) {
          UFW_DEBUG("Tracker hit {} is not inside a tracker layer: not counted in n_tracker_hits.", hit.GetId());
          continue;
        }
        ++summary.n_tracker_hits;
        summary.layers.insert(layer_key);
        summary.modules.insert(module_key);
      }
    }
  }

  void add_family_hits(const EDEPTrajectory& trajectory, hit_summary& summary) {
    for (const auto& [component, hits] : trajectory.GetHitMap()) {
      for (const auto& hit : hits) {
        summary.dE += hit.GetEnergyDeposit();
      }
      if (is_tracker(component)) {
        summary.n_tracker_segments += static_cast<int>(hits.size());
      }
    }
    for (const auto& child : trajectory.GetChildrenTrajectories()) {
      add_family_hits(child, summary);
    }
  }

  true_track make_true_track(const EDEPTrajectory& primary) {
    const vec_4d p0 = primary.GetInitialMomentum();
    const mom_4d p_start(p0.X(), p0.Y(), p0.Z(), p0.T());

    const std::vector<EDEPTrajectoryPoint> points = primary.GetTrajectoryPointsVect();
    if (points.empty()) {
      UFW_WARN("Primary {} (PDG {}) has no trajectory points: begin, end and p_end are undefined.", primary.GetId(),
               primary.GetPDGCode());
      true_track track(vec_4d(undefined, undefined, undefined, undefined));
      track.set_track_id(primary.GetId());
      track.set_pdg(primary.GetPDGCode());
      track.set_p_start(p_start);
      track.set_p_end(mom_4d(undefined, undefined, undefined, undefined));
      return track;
    }

    true_track track(points.front().GetPosition());
    track.set_track_id(primary.GetId());
    track.set_pdg(primary.GetPDGCode());
    track.set_p_start(p_start);

    // One segment per pair of consecutive trajectory points, in step order: the segment ends at point k and
    // carries what the Monte Carlo knows there (momentum, process).
    for (std::size_t k = 1; k < points.size(); ++k) {
      const vec_4d& previous = points[k - 1].GetPosition();
      const vec_4d& current  = points[k].GetPosition();

      true_track::segment s;
      s.ds         = current.Vect() - previous.Vect();
      s.sigma_xs   = 0;
      s.q_r        = dir_3d(undefined, undefined, undefined);
      s.dE         = undefined;
      s.dT         = reco::timerange(0.5 * (previous.T() + current.T()), previous.T(), current.T());
      s.p          = points[k].GetMomentum();
      s.process    = points[k].GetProcess();
      s.subprocess = points[k].GetSubprocess();
      track.push(s);
    }

    // |p| at the last point is ~0 if the particle stops, the exit momentum if it leaves the world. The mass is the
    // one of the primary, so the energy is consistent with p_start.
    const mom_3d& last_p = points.back().GetMomentum();
    const double mass    = p_start.M();
    const double last_e  = std::sqrt(last_p.Mag2() + mass * mass);
    track.set_p_end(mom_4d(last_p.X(), last_p.Y(), last_p.Z(), last_e));
    return track;
  }

  void fill_from_hits(true_track& track, const hit_summary& summary) {
    for (const auto& i : summary.grain_hits) {
      track.push(i);
    }
    for (const auto& i : summary.tracker_hits) {
      track.push(i);
    }
    for (const auto& i : summary.ecal_hits) {
      track.push(i);
    }
    track.set_n_tracker_segments(summary.n_tracker_segments);
    track.set_n_tracker_hits(summary.n_tracker_hits);
    track.set_n_layers(static_cast<int>(summary.layers.size()));
    track.set_n_modules(static_cast<int>(summary.modules.size()));
    track.set_dE(summary.dE);
    track.set_dE_primaries(summary.dE_primaries);
  }

} // namespace sand::common::true_track_details
