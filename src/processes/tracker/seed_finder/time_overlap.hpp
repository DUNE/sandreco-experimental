#pragma once

#include <common/timerange.h>

#include <algorithm>
#include <limits>

namespace sand::tracker {

  /**
   * @brief The overlap of the time intervals of some hits: when one particle can have crossed all their wires.
   *
   * Without an overlap, the start is after the end.
   */
  struct time_overlap {
    double start{-std::numeric_limits<double>::infinity()}; ///< The latest start of the intervals [ns]
    double end{std::numeric_limits<double>::infinity()};    ///< The earliest end of the intervals [ns]

    /// Of no hits: all the times
    time_overlap() = default;

    /// Of one hit: its interval
    explicit time_overlap(const reco::timerange& interval) : start(interval.earliest()), end(interval.latest()) {}

    /// Whether there is an overlap, if the times can be wrong by the tolerance [ns]
    bool exists(double tolerance) const { return start - end <= tolerance; }
  };

  /// The overlap of the hits of a and of b together
  inline time_overlap overlap(const time_overlap& a, const time_overlap& b) {
    time_overlap both;
    both.start = std::max(a.start, b.start);
    both.end   = std::min(a.end, b.end);
    return both;
  }

} // namespace sand::tracker
