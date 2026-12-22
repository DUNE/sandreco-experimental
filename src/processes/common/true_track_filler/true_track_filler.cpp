#include <true_track_filler.hpp>
#include <true_track_filler_details.hpp>

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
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
   * Each hit is attributed to Contrib[0] (hit map of EDEPTrajectory). edep-sim sorts the contributors of a hit by track
   * id and a descendant always has a larger id than its ancestors, so a hit shared by a particle and one of its
   * descendants goes to the particle. The family of a primary is the primary plus all its descendants through the
   * ParentId chain. TG4HitSegment::PrimaryId is not used. The detector of a hit (tracker, ECAL, GRAIN) is its hit
   * collection: STT or drift, EMCalSci, LArHit. For each detector, the hits of the particle itself give the hit keys,
   * n_<detector>_hits and the distinct layers and modules; the hits of the family give n_<detector>_segments and the
   * visible energy (sum of EDEPHit::GetEnergyDeposit), split into dE_vis_<detector>_primary (hits of the primary) and
   * dE_vis_<detector>_secondary (hits of its descendants). dE_vis is the total over every hit collection, as edep of
   * sand tree: it also counts the sensitive volumes outside SAND (e.g. the MPD in the hall of the DRIFT geometries).
   * The layer and module of a hit are found by navigating the geometry at the midpoint of the hit, then at its start
   * and stop: for the tracker from the volume names (as in sand tree), for the ECAL from the sand::geo_id of geoinfo
   * (module and plane). GRAIN is one volume of LAr, with no layers or modules.
   *
   * Each segment of the track lies in one region of SAND (sand::mc::region_t, active or passive volume), with the
   * region roots and the classification of `sand tree` (sand-analyses). The straight line between two consecutive
   * trajectory points is walked with exact geometry navigation, as `trackerLengthBetween` of `sand tree` does: if it
   * stays in one region it gives one segment; where it crosses from one region to another it is cut, with time and
   * momentum interpolated linearly at the cut and the process set to -1. edep-sim stores |p| = 0 at the last point of
   * a particle killed in flight (hadronic inelastic, Geant4 process 4/121, or decay, process 6), although the particle
   * still had its momentum there: a cut in that last step takes the momentum of the previous point instead of an
   * interpolation toward 0, as momentumAt of `sand tree` does. These cuts give the entry into and the exit from each
   * region (sand::mc::true_track::first_entry and last_exit); with /edep/db/set/trajectoryBoundary in the simulation
   * the cuts fall on saved trajectory points and the values are exact.
   *
   * Trajectories attached to the root of the trajectory tree whose parent was not saved (ParentId != -1) are not
   * primaries and are skipped.
   *
   * \subsection Configuration
   * None: the process has no parameters.
   *
   * \subsection Dependencies
   * | Type                     | Comment                                                                         |
   * |--------------------------|---------------------------------------------------------------------------------|
   * | `sand::edep_reader`      | Trajectories and hits of the context                                            |
   * | `sand::root_tgeomanager` | Geometry navigation: layer of each tracker and ECAL hit, region of each segment |
   * | `sand::geoinfo`          | Tracker and ECAL module and plane of a geometry path (tracker_info, ecal_info)  |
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
    const auto& gi   = instance<geoinfo>();
    auto& tgm        = instance<root_tgeomanager>();
    auto& tracks     = set<mc::true_tracks>("tracks");

    auto navigator = tgm.navigator();

    for (const auto& primary : edep.GetChildrenTrajectories()) {
      if (primary.GetParentId() != -1) {
        UFW_DEBUG("Trajectory {} is attached to the root but is not a primary: skipped.", primary.GetId());
        continue;
      }

      true_track_details::hit_summary summary;
      true_track_details::add_own_hits(primary, *navigator, gi, summary);
      true_track_details::add_family_hits(primary, summary);

      mc::true_track track = true_track_details::make_true_track(primary, *navigator);
      true_track_details::fill_from_hits(track, summary);
      true_track_details::fill_from_segments(track);
      tracks.emplace_back(std::move(track));
    }

    UFW_INFO("Built {} true tracks.", tracks.size());
  }

} // namespace sand::common
