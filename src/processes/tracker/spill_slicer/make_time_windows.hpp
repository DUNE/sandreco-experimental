#pragma once

#include <common/timerange.h>
#include <tracker/hit.h>
#include <tracker/time_windows.h>

#include <ufw/utils.hpp>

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
   * 1. The hits are ordered by the start (earliest) of their crossing interval, sand::tracker::hit::t(), equal starts
   *    by position in the store (time_ordered_hits()), so that the result is reproducible.
   * 2. A window starts with the first hit; each following hit joins it if its interval overlaps the window or starts
   *    at most `margin` after its end (start - end <= margin); otherwise it starts the next window. The end of a
   *    window is the largest end of the intervals of its hits.
   * 3. Each window is a sand::reco::timerange with earliest the start of its first hit, latest the smallest double
   *    above the largest end of its hits (the windows are half-open, [earliest, latest), as those of the ECAL slicer:
   *    the hits are selected by the start of their interval, and the bound must include the last of them), and best
   *    the median of the best times of its hits (the midpoint of the two central values for an even number of hits).
   *
   * The windows are ordered and disjoint by construction: a window starts more than `margin` after the end of the
   * previous one. Each hit has the start of its interval in exactly one window, unless its window has fewer than
   * `min_hits` hits and is dropped.
   *
   * @param hits     The store of tracker hits
   * @param margin   Largest gap [ns] between the end of a window and the start of a hit that still joins it; >= 0
   * @param min_hits Smallest number of hits of a window that is kept; >= 1
   * @return The windows, ordered by time; none without hits
   * @throws ufw::exception if margin is negative or not finite, if min_hits is zero, or if the crossing interval of
   *         a hit is not finite (earliest, best or latest; the hit builder never makes such a hit)
   */
  inline std::vector<reco::timerange> make_time_windows(const tracker_hits& hits, double margin, std::size_t min_hits) {
    if (!std::isfinite(margin) || margin < 0.) {
      UFW_ERROR("sand::tracker::make_time_windows: the margin must be a finite number >= 0, got {}.", margin);
    }
    if (min_hits == 0) {
      UFW_ERROR("sand::tracker::make_time_windows: the minimum number of hits of a window must be at least 1.");
    }
    for (std::size_t i = 0; i < hits.size(); ++i) {
      auto const t = hits[i].t();
      if (!std::isfinite(t.earliest()) || !std::isfinite(t.best()) || !std::isfinite(t.latest())) {
        UFW_ERROR("sand::tracker::make_time_windows: hit {} has a crossing interval {} that is not finite.", i, t);
      }
    }

    std::vector<reco::timerange> windows;
    auto const refs = time_ordered_hits(hits);
    std::vector<double> bests;

    // Close the window of the hits in bests, from earliest to the end `end`
    auto const close = [&](double earliest, double end) {
      if (bests.size() >= min_hits) {
        std::sort(bests.begin(), bests.end());
        std::size_t const n = bests.size();
        // Both central values are in [earliest, end]: so is their midpoint, computed as a + (b - a) / 2
        double const best = n % 2 == 1 ? bests[n / 2] : bests[n / 2 - 1] + (bests[n / 2] - bests[n / 2 - 1]) * 0.5;
        windows.emplace_back(best, earliest, std::nextafter(end, std::numeric_limits<double>::infinity()));
      }
      bests.clear();
    };

    double earliest = 0.;
    double end      = 0.;
    for (auto const& r : refs) {
      auto const t = hits[r.position()].t();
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
