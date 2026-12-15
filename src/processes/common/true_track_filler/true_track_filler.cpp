#include <true_track_filler.hpp>
#include <true_track_filler_details.hpp>

#include <edep_reader/edep_reader.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/factory.hpp>
#include <ufw/utils.hpp>

#include <utility>

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::common::true_track_filler)

namespace sand::common {

  /**
   * \class sand::common::true_track_filler
   *
   * \brief Builds one sand::mc::true_track per primary particle from the edep-sim truth.
   *
   * Port of the per-primary truth of `sand tree` (sand-analyses, `src/produce/tree.cpp`). One context is one entry
   * of `EDepSimEvents`, that is one neutrino interaction.
   *
   * Each hit is attributed to its first contributor (hit map of EDEPTrajectory); the family of a primary is the
   * primary plus all its descendants through the ParentId chain. TG4HitSegment::PrimaryId is not used. Hits of the
   * particle itself give the hit keys, n_tracker_hits, n_layers, n_modules and dE_primaries; hits of the family give
   * dE and n_tracker_segments. A tracker hit is the STT or drift hit collection; its layer and module are found by
   * navigating the geometry at the midpoint of the hit, then at its start and stop.
   *
   * Each segment of the track lies in one region of SAND (sand::mc::region_t, active or passive volume), with the
   * region roots and the classification of `sand tree` (sand-analyses). The straight line between two consecutive
   * trajectory points is walked with exact geometry navigation, as `trackerLengthBetween` of `sand tree` does: if it
   * stays in one region it gives one segment; where it crosses from one region to another it is cut, with time and
   * momentum interpolated linearly at the cut and the process set to -1.
   *
   * Trajectories attached to the root of the trajectory tree whose parent was not saved (ParentId != -1) are not
   * primaries and are skipped.
   *
   * \subsection Configuration
   * None: the process has no parameters.
   *
   * \subsection Dependencies
   * | Type                     | Comment                                                                |
   * |--------------------------|------------------------------------------------------------------------|
   * | `sand::edep_reader`      | Trajectories and hits of the context                                   |
   * | `sand::root_tgeomanager` | Geometry navigation: tracker layer of each hit, region of each segment |
   *
   * \subsection Requirements
   * None: the process reads only complex data.
   *
   * \subsection Products
   * | Name     | Type                    | Comment                          |
   * |----------|-------------------------|----------------------------------|
   * | `tracks` | `sand::mc::true_tracks` | One element per primary particle |
   */

  true_track_filler::true_track_filler() : process({}, {{"tracks", "sand::mc::true_tracks"}}) {
    UFW_DEBUG("Creating a true_track_filler process at {}", fmt::ptr(this));
  }

  void true_track_filler::run() {
    const auto& edep = instance<edep_reader>();
    auto& tgm        = instance<root_tgeomanager>();
    auto& tracks     = set<mc::true_tracks>("tracks");

    auto navigator = tgm.navigator();

    for (const auto& primary : edep.GetChildrenTrajectories()) {
      if (primary.GetParentId() != -1) {
        UFW_DEBUG("Trajectory {} is attached to the root but is not a primary: skipped.", primary.GetId());
        continue;
      }

      true_track_details::hit_summary summary;
      true_track_details::add_own_hits(primary, *navigator, summary);
      true_track_details::add_family_hits(primary, summary);

      mc::true_track track = true_track_details::make_true_track(primary, *navigator);
      true_track_details::fill_from_hits(track, summary);
      tracks.emplace_back(std::move(track));
    }

    UFW_INFO("Built {} true tracks.", tracks.size());
  }

} // namespace sand::common
