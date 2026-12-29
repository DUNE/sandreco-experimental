#pragma once

#include <common/timerange.h>

#include <algorithm>
#include <limits>

namespace sand::tracker {

  /**
   * @brief The times at which one particle can have crossed the wires of a set of hits.
   *
   * Each hit has an interval of possible times. The set has a common time if its latest start is after its earliest end
   * by at most a tolerance, the error allowed on the times.
   */
  class common_time {
   public:
    /// Of an empty set, compatible with everything
    common_time() = default;

    /// Of one hit
    explicit common_time(const reco::timerange& interval)
      : m_latest_start(interval.earliest()), m_earliest_end(interval.latest()) {}

    /// Of the hits of two sets together
    common_time operator+ (const common_time& other) const {
      common_time sum;
      sum.m_latest_start = std::max(m_latest_start, other.m_latest_start);
      sum.m_earliest_end = std::min(m_earliest_end, other.m_earliest_end);
      return sum;
    }

    /// Whether the hits have a common time
    bool exists(double tolerance) const { return m_latest_start - m_earliest_end <= tolerance; }

   private:
    double m_latest_start{-std::numeric_limits<double>::infinity()}; ///< [ns]
    double m_earliest_end{std::numeric_limits<double>::infinity()};  ///< [ns]
  };

} // namespace sand::tracker
