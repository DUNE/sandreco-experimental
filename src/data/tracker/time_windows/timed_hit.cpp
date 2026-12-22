#include "timed_hit.hpp"

#include <algorithm>

namespace sand::tracker {

  std::vector<timed_hit> time_ordered_hits(const tracker_hits& hits) {
    std::vector<timed_hit> refs;
    refs.reserve(hits.size());
    for (std::size_t i = 0; i < hits.size(); ++i) {
      refs.emplace_back(hits.key(i), hits[i].crossing_interval().earliest());
    }
    std::sort(refs.begin(), refs.end(), [](const timed_hit& lhs, const timed_hit& rhs) {
      return lhs.t() < rhs.t() || (lhs.t() == rhs.t() && lhs.position() < rhs.position());
    });
    return refs;
  }

} // namespace sand::tracker
