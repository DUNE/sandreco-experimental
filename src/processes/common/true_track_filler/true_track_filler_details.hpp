#pragma once

#include <common/true_track.h>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <vector>

class EDEPTrajectory;

namespace sand {
  class geoinfo;
}

namespace sand::common::true_track_details {

  /// Layer and module of a point of a detector, as numbers made from its sand::geo_id: two points are in the same
  /// layer (module) if they have the same layer (module) number.
  struct layer_module {
    std::uint32_t layer;
    std::uint32_t module;
  };

  /// What the hits of one context say about one particle in one detector (tracker, ECAL, GRAIN, or the
  /// collections SAND does not know).
  struct detector_summary {
    int n_hits              = 0; // hits of the particle itself (tracker and ECAL: those found in a layer)
    int n_hits_family       = 0; // hits of the particle and of its descendants
    double dE_vis           = 0; //[MeV] hits of the particle itself
    double dE_vis_secondary = 0; //[MeV]
    std::set<std::uint32_t> layers;
    std::set<std::uint32_t> modules;
  };

  /// What the hits of one context say about one particle.
  struct hit_summary {
    detector_summary tracker;
    detector_summary ecal;
    detector_summary grain;
    detector_summary other;
    std::vector<mc::grain_truth_index> grain_hits;
    std::vector<mc::tracker_truth_index> tracker_hits;
    std::vector<mc::ecal_truth_index> ecal_hits;
  };

  /// \return true for the hit collections of the tracker (STT and DRIFT).
  bool is_tracker(subdetector_t component);

  /// Layer (supermodule and plane of the sand::geo_id) and module (supermodule) of the tracker volume at the geometry
  /// \p path, from geoinfo::tracker_info::id for the tracker of the geometry (DRIFT, STT or generic drift).
  /// \return nothing if the path is not a cell or a straw of the tracker (e.g. a target, a frame, a Mylar foil).
  std::optional<layer_module> tracker_layer(const geoinfo& gi, const geo_path& path);

  /// Layer (region, supermodule and plane of the sand::geo_id) and module (region and supermodule) of the ECAL volume
  /// at the geometry \p path, from geoinfo::ecal_info::id. \return nothing if the path is not an ECAL active slab.
  std::optional<layer_module> ecal_layer(const geoinfo& gi, const geo_path& path);

  /// Region of the current point of \p navigator: the region of the innermost volume, from the current node up to
  /// the top of the geometry, that is a region root (same logic as classifyPath in sand-analyses).
  /// \return OTHER if no volume above the point is a region root.
  subdetector_t classify(const root_tgeomanager::tgeonav& navigator);

  /// Adds to \p summary the hits of the particle itself: hit keys and, for the tracker and the ECAL, layers and
  /// modules.
  void add_own_hits(const EDEPTrajectory& particle, root_tgeomanager::tgeonav& navigator, const geoinfo& gi,
                    hit_summary& summary);

  /// Adds to \p summary the visible energy and the number of the hits of \p trajectory and of all its descendants,
  /// per detector: dE_vis (hits of the particle of the track, \p is_particle true), dE_vis_secondary (hits of its
  /// descendants) and n_hits_family.
  void add_family_hits(const EDEPTrajectory& trajectory, hit_summary& summary, bool is_particle = true);

  /// Builds the true_track of one particle: identity, 4-momenta, begin and the segments between consecutive trajectory
  /// points, cut where the line crosses from one region of SAND to another, so that each segment lies in one region.
  /// Each segment has its true energy loss (dE) and the visible energy of the hits of the particle in it (dE_vis).
  mc::true_track make_true_track(const EDEPTrajectory& particle, root_tgeomanager::tgeonav& navigator);

  /// Copies into \p track the hit keys and, per detector, the counts and the visible energies of \p summary; dE_vis
  /// is the visible energy of the family in every hit collection.
  void fill_from_hits(mc::true_track& track, const hit_summary& summary);

  /// Sets the n_<detector>_segments of \p track from its segments.
  void fill_from_segments(mc::true_track& track);

} // namespace sand::common::true_track_details
