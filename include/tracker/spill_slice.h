#pragma once

#include <common/data.h>
#include <common/timerange.h>
#include <tracker/wire_hit.h>

#include <vector>

namespace sand::tracker {

  /**
   * @brief A group of hits compatible in time, and the interval of time they cover.
   *
   * The slices of a spill (sand::tracker::spill_slices) are made by sand::tracker::spill_slicer. They are ordered by
   * time and do not overlap, none is empty, and every hit of the store is in exactly one of them.
   */
  struct spill_slice {
    /// From the start of the first hit to the latest end of the hits [ns]; the best time is the middle
    reco::timerange interval;
    /// Keys of the hits in the store `tracker_hits_store`, by the start of their crossing interval; equal starts by
    /// position in the store
    std::vector<tracker_hits_index> hits;
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, spill_slice, spill_slices)
