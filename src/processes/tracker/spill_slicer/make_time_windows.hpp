#pragma once

#include <common/timerange.h>
#include <tracker/wire_hit.h>
#include <tracker/time_windows.h>

#include <ufw/utils.hpp>

#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

/**
 * @file make_time_windows.hpp
 * @brief The algorithm of sand::tracker::spill_slicer, header-only so that the standalone test reaches it without the
 *        framework.
 */

namespace sand::tracker {

  /**
   * @brief Time windows from the crossing intervals of the tracker hits.
   *
   * 1. The hits are ordered by the start (earliest) of their crossing interval, sand::tracker::wire_hit::crossing_interval(), equal starts
   *    by position in the store (time_ordered_hits()), so that the result is reproducible.
   * 2. A window starts with the first hit; each following hit joins it if its interval overlaps the window or starts
   *    at most `margin` after its end (start - end <= margin); otherwise it starts the next window. The end of a
   *    window is the largest end of the intervals of its hits.
   * 3. Each window is a sand::reco::timerange with earliest the start of its first hit, latest the smallest double
   *    above the largest end of its hits (the windows are half-open, [earliest, latest), as those of the ECAL slicer:
   *    the hits are selected by the start of their interval, and the bound must include the last of them), and best
   *    the median of the best times of its hits, TMath::Median (the midpoint of the two central values for an even
   *    number of hits).
   *
   * The windows are ordered and disjoint by construction: a window starts more than `margin` after the end of the
   * previous one. Each hit has the start of its interval in exactly one window, unless its window has fewer than
   * `min_hits` hits and is dropped.
   *
   * @param hits     The store of tracker hits
   * @param margin   Largest gap [ns] between the end of a window and the start of a hit that still joins it; >= 0
   * @param min_hits Smallest number of hits of a window that is kept; >= 1
   * @return The windows, ordered by time; none without hits
   * @pre margin finite and >= 0, min_hits >= 1: not checked here, their owner (sand::tracker::spill_slicer) checks
   *      them at configuration
   * @pre the crossing interval of every hit is finite (earliest, best and latest): not checked here, the hit builder
   *      checks it as it makes each hit (make_hit())
   */
  inline std::vector<reco::timerange> make_time_windows(const tracker_hits& hits, double margin, std::size_t min_hits) {
    std::vector<reco::timerange> windows;
    auto const refs = time_ordered_hits(hits);
    std::vector<double> bests;

    // Close the window of the hits in bests, from earliest to the end `end`
    auto const close = [&](double earliest, double end) {
      if (bests.size() >= min_hits) {
        // Both central values are in [earliest, end]: so is their midpoint 0.5 * (a + b), the rounding being monotonic
        double const best = TMath::Median(static_cast<Long64_t>(bests.size()), bests.data());
        windows.emplace_back(best, earliest, std::nextafter(end, std::numeric_limits<double>::infinity()));
      }
      bests.clear();
    };

    double earliest = 0.;
    double end      = 0.;
    for (auto const& r : refs) {
      auto const t = hits[r.position()].crossing_interval();
      // The gap start - end, not start against end + margin: the sum would round a gap just above the margin to it
      if (!bests.empty() && t.earliest() - end > margin) {
        close(earliest, end);
      }
      if (bests.empty()) {
        earliest = t.earliest();
        end      = t.latest();
      }
      end = std::max(end, t.latest());
      bests.push_back(t.best());
    }
    if (!bests.empty()) {
      close(earliest, end);
    }
    return windows;
  }

} // namespace sand::tracker
