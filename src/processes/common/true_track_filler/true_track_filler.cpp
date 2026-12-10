#include <true_track_filler.hpp>
#include <true_track_filler_details.hpp>

#include <edep_reader/edep_reader.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/factory.hpp>
#include <ufw/utils.hpp>

#include <utility>

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::common::true_track_filler)

namespace sand::common {

  true_track_filler::true_track_filler() : process({}, {{"tracks", "sand::true_tracks"}}) {
    UFW_DEBUG("Creating a true_track_filler process at {}", fmt::ptr(this));
  }

  void true_track_filler::run() {
    const auto& edep = instance<edep_reader>();
    auto& tgm        = instance<root_tgeomanager>();
    auto& tracks     = set<true_tracks>("tracks");

    auto navigator = tgm.navigator();

    for (const auto& primary : edep.GetChildrenTrajectories()) {
      if (primary.GetParentId() != -1) {
        UFW_DEBUG("Trajectory {} is attached to the root but is not a primary: skipped.", primary.GetId());
        continue;
      }

      true_track_details::hit_summary summary;
      true_track_details::add_own_hits(primary, *navigator, summary);
      true_track_details::add_family_hits(primary, summary);

      true_track track = true_track_details::make_true_track(primary);
      true_track_details::fill_from_hits(track, summary);
      tracks.emplace_back(std::move(track));
    }

    UFW_INFO("Built {} true tracks.", tracks.size());
  }

} // namespace sand::common
