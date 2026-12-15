#pragma once

#include <common/true_track.h>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <set>
#include <string>
#include <vector>

class EDEPTrajectory;

namespace sand::common::true_track_details {

  /// What the hits of one context say about one primary particle.
  // TODO: add the same summary for the other components.
  struct hit_summary {
    int n_tracker_segments = 0;
    int n_tracker_hits     = 0;
    double dE              = 0; //[MeV]
    double dE_primaries    = 0; //[MeV]
    std::set<std::string> layers;
    std::set<std::string> modules;
    std::vector<mc::grain_truth_index> grain_hits;
    std::vector<mc::tracker_truth_index> tracker_hits;
    std::vector<mc::ecal_truth_index> ecal_hits;
  };

  /// \return true for the hit collections of the tracker (STT and DRIFT).
  // TODO: the same for the hit collections of the other subdetectors.
  bool is_tracker(subdetector_t component);

  /// Finds the keys of the tracker layer (view) and module (station) that contain the geometry \p path.
  /// \return false if no layer is found along the path.
  bool tracker_keys(const std::string& path, std::string& layer_key, std::string& module_key);

  /// Region of the geometry \p path: the region of the innermost volume of the path that is a region root (same
  /// logic as classifyPath in sand-analyses). \return mc::kOther if no volume of the path is a region root.
  mc::region_t classify_path(const std::string& path);

  /// Adds to \p summary the hits of the primary itself: hit keys, tracker hits, layers, modules, dE_primaries.
  void add_own_hits(const EDEPTrajectory& primary, root_tgeomanager::tgeonav& navigator, hit_summary& summary);

  /// Adds to \p summary the hits of \p trajectory and of all its descendants: dE and n_tracker_segments.
  void add_family_hits(const EDEPTrajectory& trajectory, hit_summary& summary);

  /// Builds the true_track of one primary: identity, 4-momenta, begin and the segments between consecutive trajectory
  /// points, cut where the line crosses from one region of SAND to another, so that each segment lies in one region.
  mc::true_track make_true_track(const EDEPTrajectory& primary, root_tgeomanager::tgeonav& navigator);

  /// Copies into \p track the hit keys and the counts of \p summary.
  void fill_from_hits(mc::true_track& track, const hit_summary& summary);

} // namespace sand::common::true_track_details
