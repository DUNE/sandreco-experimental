#pragma once

#include <common/data.h>
#include <tracker/state.h>
#include <tracker/wire_hit.h>
#include <tracker/wire_side.h>

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace sand::tracker {

  /// A hit of a track, as the fit sees it.
  struct track_hit {
    tracker_hits_index hit;          ///< Its key in the `tracker_hits` store
    wire_side side{wire_side::left}; ///< The side of the wire with the larger weight
    double weight{0.};               ///< How much the hit belongs to the track: the sum of the weights of its two sides
  };

  /// The fit of a track with the mass of one particle.
  struct track_fit {
    int particle{0};           ///< PDG code: 13, 211 or 2212
    std::vector<state> states; ///< On every plane, along the motion; empty if the fit failed
    double chi2{std::numeric_limits<double>::quiet_NaN()}; ///< NaN if the fit failed
    double ndf{std::numeric_limits<double>::quiet_NaN()};  ///< Sum of the weights minus 6; NaN if the fit failed
    std::string failure;                                   ///< What failed, and where; empty if the fit succeeded
  };

  /**
   * @brief A track of the tracker: its hits, and one fit for each particle that it can be.
   *
   * Which particle it is, is not decided here. The fits share the hits, with their sides and weights. The distance of
   * the track from a wire is not stored: it follows from the state on the plane of the wire.
   */
  struct track {
    std::size_t slice{0};        ///< Index of its slice in the sand::tracker::spill_slices of the job
    std::vector<track_hit> hits; ///< Along the motion
    std::vector<track_fit> fits; ///< Muon, pion, proton; at least one succeeded
  };

} // namespace sand::tracker

// The types inside a track get a ROOT streamer only when declared (see tracker/digi.h)
UFW_DECLARE_UNMANAGED_DATA(sand::tracker::track_hit)
UFW_DECLARE_UNMANAGED_DATA(sand::tracker::track_fit)
SAND_DATA_COLLECTION(sand::tracker, track, tracks)
