#pragma once

#include <common/timerange.h>
#include <tracker/wire_hit.h>

#include <cstddef>
#include <vector>

/**
 * @file time_windows.hpp
 * @brief The time windows of the store of tracker hits: the algorithm of sand::tracker::spill_slicer
 *        (make_time_windows()), the hits of each window for the consumers of the windows (hits_per_window()), and the
 *        two time tests of the chain (in_half_open_interval(), in_closed_interval()). Part of the time windows library
 *        (sand_tracker_time_windows).
 *
 * The windows (sand::reco::timeranges) are half-open intervals [earliest, latest) of the start of the crossing interval
 * of the hits, sand::tracker::wire_hit::crossing_interval().earliest(). A consumer reads the flat store and the windows
 * and slices locally with sand::reco::timeslicer: the hits are never copied or split. See
 * docs/tracker/pattern_recognition.md.
 */

namespace sand::tracker {

  /**
   * @brief Time windows from the crossing intervals of the tracker hits.
   *
   * 1. The hits are ordered by the start (earliest) of their crossing interval,
   *    sand::tracker::wire_hit::crossing_interval(), equal starts by position in the store (time_ordered_hits()), so
   *    that the result is reproducible.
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
  std::vector<reco::timerange> make_time_windows(const tracker_hits& hits, double margin, std::size_t min_hits);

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
   * @throws ufw::exception if a window is not a nonempty interval with earliest <= best <= latest, or if the windows
   *         are not ordered and disjoint
   * @pre the crossing interval of every hit is finite: not checked here, the hit builder checks it as it makes each
   *      hit
   */
  std::vector<std::vector<tracker_hits_index>> hits_per_window(const tracker_hits& hits,
                                                               const reco::timeranges& windows);

  /**
   * @brief Whether a time is compatible with a time window [earliest, latest): t >= earliest - tolerance and
   *        t < latest + tolerance, the window half-open as those of sand::tracker::spill_slicer.
   *
   * The test of the seeds against their window: the window holds the whole crossing intervals of its hits, so the
   * crossing time of a particle of the window is inside it but for the TDC resolution; the tolerance allows for it.
   * The upper end is excluded, as in the window; in_closed_interval() includes it.
   *
   * @param t         Time [ns]
   * @param earliest  Start of the window [ns]
   * @param latest    End of the window, excluded [ns]
   * @param tolerance Largest distance outside the window [ns], >= 0
   * @return false for a NaN time
   */
  bool in_half_open_interval(double t, double earliest, double latest, double tolerance);

  /**
   * @brief Whether a time is compatible with a closed interval [earliest, latest]: earliest - tolerance <= t <=
   *        latest + tolerance.
   *
   * The time gate of the track finding: a predicted crossing time against the crossing-time interval of a hit
   * (sand::tracker::wire_hit::crossing_interval(), the times at which a particle can cross the plane of the wire
   * given the TDC), whose ends are both possible times. in_half_open_interval() excludes the upper end.
   *
   * @param t         Time [ns]
   * @param earliest  Start of the interval [ns]
   * @param latest    End of the interval, included [ns]
   * @param tolerance Largest distance outside the interval [ns], >= 0
   * @return false for a NaN time
   */
  bool in_closed_interval(double t, double earliest, double latest, double tolerance);

} // namespace sand::tracker
