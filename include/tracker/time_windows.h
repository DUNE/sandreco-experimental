#pragma once

#include <common/timerange.h>
#include <common/timeslicer.h>
#include <tracker/hit.h>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

/**
 * @file time_windows.h
 * @brief Tracker hits per time window: the adapter between the store `tracker_hits` and the windows of
 *        sand::tracker::spill_slicer, for the consumers of the windows (seed, track finding).
 *
 * The windows (sand::reco::timeranges) are half-open intervals [earliest, latest) of the start of the crossing interval
 * of the hits, sand::tracker::hit::t().earliest(). A consumer reads the flat store and the windows and slices locally
 * with sand::reco::timeslicer: the hits are never copied or split. See docs/tracker/pattern_recognition.md.
 */

namespace sand::tracker {

  /**
   * @brief A time-ordered reference to a hit of the store `tracker_hits`, for sand::reco::timeslicer.
   *
   * Holds the key of the hit and the time t() the windows are made of: the start (earliest) of the interval of the
   * crossing times of the hit, sand::tracker::hit::t().earliest(). It does not resolve the key, so it can be used
   * without a context; the hit is *key() in the context of the store.
   */
  class timed_hit {
   public:
    /**
     * @brief Reference to a hit.
     * @param key  Key of the hit in its store
     * @param time Start of its crossing interval [ns], sand::tracker::hit::t().earliest()
     */
    timed_hit(tracker_hits_index key, double time) : m_key(key), m_time(time) {}

    /// Start of the crossing interval of the hit [ns]: the time of the windows, used by sand::reco::timeslicer
    double t() const { return m_time; }

    /// Key of the hit in the store `tracker_hits`
    const tracker_hits_index& key() const { return m_key; }

    /// Position of the hit in the store
    std::size_t position() const { return m_key.get(); }

   private:
    tracker_hits_index m_key; ///< Key of the hit
    double m_time;            ///< Start of the crossing interval [ns]
  };

  /**
   * @brief The hits of a store as time-ordered references: by t() (the start of the crossing interval), equal times by
   *        position in the store, so that the order is reproducible.
   * @param hits The store of tracker hits
   * @throws ufw::exception if the start of the crossing interval of a hit is not finite (the hit builder never makes
   *         such a hit)
   */
  inline std::vector<timed_hit> time_ordered_hits(const tracker_hits& hits) {
    std::vector<timed_hit> refs;
    refs.reserve(hits.size());
    for (std::size_t i = 0; i < hits.size(); ++i) {
      double const t = hits[i].t().earliest();
      if (!std::isfinite(t)) {
        UFW_ERROR("sand::tracker::time_ordered_hits: hit {} has a crossing interval {} that does not start at a finite "
                  "time.",
                  i, hits[i].t());
      }
      refs.emplace_back(hits.key(i), t);
    }
    std::sort(refs.begin(), refs.end(), [](const timed_hit& lhs, const timed_hit& rhs) {
      return lhs.t() < rhs.t() || (lhs.t() == rhs.t() && lhs.position() < rhs.position());
    });
    return refs;
  }

  /**
   * @brief The keys of the hits of each time window.
   *
   * The hits are ordered by time_ordered_hits() and sliced with sand::reco::timeslicer::slice_disjoint(): a hit
   * belongs to the window [earliest, latest) that contains the start of its crossing interval, and to at most one
   * window. A hit outside every window (for example in a window dropped by the `min_hits` of the slicer) is in none.
   *
   * @param hits    The store of tracker hits
   * @param windows The time windows: ordered and disjoint, as sand::tracker::spill_slicer makes them
   * @return One vector per window, in the order of the windows, with the keys of its hits ordered by time (equal times
   *         by position in the store); empty for a window without hits
   * @throws ufw::exception if a window is not a nonempty interval with earliest <= best <= latest, if the windows are
   *         not ordered and disjoint, or if a hit does not start at a finite time
   */
  inline std::vector<std::vector<tracker_hits_index>> hits_per_window(const tracker_hits& hits,
                                                                      const reco::timeranges& windows) {
    for (std::size_t i = 0; i < windows.size(); ++i) {
      auto const& w = windows[i];
      if (std::isnan(w.earliest()) || std::isnan(w.latest()) || std::isnan(w.best()) || !(w.earliest() < w.latest())
          || w.earliest() > w.best() || w.best() > w.latest() || (i != 0 && windows[i - 1].latest() > w.earliest())) {
        UFW_ERROR("sand::tracker::hits_per_window: the time windows must be ordered, disjoint, nonempty intervals "
                  "with earliest <= best <= latest; window {} is {}.",
                  i, w);
      }
    }
    std::vector<std::vector<tracker_hits_index>> result(windows.size());
    if (windows.empty()) {
      return result;
    }
    auto const refs = time_ordered_hits(hits);
    reco::timeslicer const slicer(std::vector<reco::timerange>(windows.begin(), windows.end()));
    // slice_disjoint() leaves out the windows without hits: match each slice with its window by its bounds, the
    // windows being disjoint
    std::size_t w = 0;
    for (auto const& slice : slicer.slice_disjoint(refs.begin(), refs.end())) {
      while (windows[w].earliest() != slice.earliest() || windows[w].latest() != slice.latest()) {
        ++w;
      }
      auto& keys = result[w];
      keys.reserve(slice.size());
      for (auto const& r : slice) {
        keys.push_back(r.key());
      }
      ++w;
    }
    return result;
  }

} // namespace sand::tracker
