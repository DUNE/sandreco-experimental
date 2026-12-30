#pragma once

#include <common/data.h>
#include <tracker/state.h>
#include <tracker/wire_hit.h>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /**
   * @brief The hits of a track that is still to be fitted, and where the fit starts: what a track finder gives to the
   *        fit. The sides of the wires are not in it, because the fit decides them.
   */
  struct track_candidate {
    tracker::state state;                 ///< On the last plane of the track along the motion, with its covariance
    std::size_t slice{0};                 ///< Index of its slice in the sand::tracker::spill_slices of the job
    std::vector<tracker_hits_index> hits; ///< Keys of its hits in the `tracker_hits` store, sorted, each once
    int particle{0};                      ///< PDG code, without sign, of the particle used to follow the track
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, track_candidate, track_candidates)
