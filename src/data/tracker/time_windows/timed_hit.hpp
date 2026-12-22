#pragma once

#include <tracker/wire_hit.h>

#include <cstddef>
#include <vector>

/**
 * @file timed_hit.hpp
 * @brief The time order of the store of tracker hits, `tracker_hits`: a time-ordered reference to a hit
 *        (sand::tracker::timed_hit) and the hits of a store in that order (sand::tracker::time_ordered_hits()). Part
 *        of the time windows library (sand_tracker_time_windows).
 *
 * The time of a hit is the start of its crossing interval, sand::tracker::wire_hit::crossing_interval().earliest():
 * the time windows of sand::tracker::spill_slicer are made of it. See docs/tracker/pattern_recognition.md.
 */

namespace sand::tracker {

  /**
   * @brief A time-ordered reference to a hit of the store `tracker_hits`, for sand::reco::timeslicer.
   *
   * Holds the key of the hit and the time t() the windows are made of: the start (earliest) of the interval of the
   * crossing times of the hit, sand::tracker::wire_hit::crossing_interval().earliest(). It does not resolve the key,
   * so it can be used without a context; the hit is *key() in the context of the store.
   */
  class timed_hit {
   public:
    /**
     * @brief Reference to a hit.
     * @param key  Key of the hit in its store
     * @param time Start of its crossing interval [ns], sand::tracker::wire_hit::crossing_interval().earliest()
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
   * @return One reference per hit of the store, in that order
   * @pre the crossing interval of every hit is finite: not checked here, the hit builder checks it as it makes each
   *      hit
   */
  std::vector<timed_hit> time_ordered_hits(const tracker_hits& hits);

} // namespace sand::tracker
