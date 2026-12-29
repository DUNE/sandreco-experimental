#pragma once

#include <tracker/spill_slice.h>
#include <tracker/wire_hit.h>

#include <vector>

namespace sand::tracker {

  /**
   * @brief Divide the hits of a spill into slices, separated by gaps longer than the margin.
   *
   * In the order of the start of their crossing interval, a hit joins the current slice if it starts at most `margin`
   * after the end of the slice; otherwise it opens the next one.
   *
   * @param hits   The store of the tracker hits. Every crossing interval is finite: the hit builder checks it
   * @param margin Longest gap inside a slice [ns], finite and >= 0: the spill slicer checks it
   * @return The slices, ordered by time; none without hits
   */
  std::vector<spill_slice> make_spill_slices(const tracker_hits& hits, double margin);

} // namespace sand::tracker
