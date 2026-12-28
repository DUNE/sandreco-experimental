// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "kalman_wire.hpp"

namespace sand::tracker::kalman {

  located_hit make_located_hit(sand::tracker::tracker_hits_index key, const sand::tracker::tracker_hits& hits,
                               const sand::geoinfo::tracker_info& tracker, const tracker_calibration& calibration) {
    auto const& hit  = hits[key.get()];
    auto const& wire = tracker.wire_at(hit.channel());
    return {key.get(), &wire, calibration.at(wire), hit.tdc(), hit.crossing_interval(), tracker.place(wire)};
  }

} // namespace sand::tracker::kalman
