#include <true_track_filler.hpp>
#include <true_track_filler_details.hpp>

#include <edep_reader/EDEPTrajectory.h>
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
   * \brief Builds one sand::mc::true_track per edep-sim trajectory (primaries and secondaries), with its segments per
   * region of SAND and its hit counts and visible energies per detector. See README.md in this folder.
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

    // every trajectory of the tree, depth first: primaries, then their descendants
    const auto add_track = [&](const EDEPTrajectory& particle, const auto& self) -> void {
      true_track_details::hit_summary summary;
      true_track_details::add_own_hits(particle, *navigator, gi, summary);
      true_track_details::add_family_hits(particle, summary);

      mc::true_track track = true_track_details::make_true_track(particle, *navigator);
      true_track_details::fill_from_hits(track, summary);
      true_track_details::fill_from_segments(track);
      tracks.emplace_back(std::move(track));

      for (const auto& child : particle.GetChildrenTrajectories()) {
        self(child, self);
      }
    };
    for (const auto& particle : edep.GetChildrenTrajectories()) {
      add_track(particle, add_track);
    }

    UFW_INFO("Built {} true tracks.", tracks.size());
  }

} // namespace sand::common
