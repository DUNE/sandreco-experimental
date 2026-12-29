#include "make_spill_slices.hpp"

#include <common/timerange.h>

#include <algorithm>
#include <cstddef>
#include <numeric>

namespace sand::tracker {

  namespace {

    // The positions of the hits in the store, by the start of their interval; equal starts by position
    std::vector<std::size_t> time_ordered_positions(const tracker_hits& hits) {
      std::vector<std::size_t> positions(hits.size());
      std::iota(positions.begin(), positions.end(), std::size_t{0});
      std::stable_sort(positions.begin(), positions.end(), [&hits](std::size_t lhs, std::size_t rhs) {
        return hits[lhs].crossing_interval().earliest() < hits[rhs].crossing_interval().earliest();
      });
      return positions;
    }

    // The interval with its end moved to `latest`, if this is later; the best time is the middle
    reco::timerange widened(const reco::timerange& interval, double latest) {
      double const end = std::max(interval.latest(), latest);
      return reco::timerange(0.5 * (interval.earliest() + end), interval.earliest(), end);
    }

  } // namespace

  std::vector<spill_slice> make_spill_slices(const tracker_hits& hits, double margin) {
    std::vector<spill_slice> slices;
    for (std::size_t const position : time_ordered_positions(hits)) {
      auto const& crossing = hits[position].crossing_interval();
      // distance() takes as first the interval with the earlier best time. The hits are ordered by start, so the
      // decision is always start - end > margin: when the hit has the earlier best time, it overlaps the slice
      if (slices.empty() || reco::distance(slices.back().interval, crossing) > margin) {
        slices.push_back({crossing, {}});
      } else {
        slices.back().interval = widened(slices.back().interval, crossing.latest());
      }
      slices.back().hits.push_back(hits.key(position));
    }
    return slices;
  }

} // namespace sand::tracker
