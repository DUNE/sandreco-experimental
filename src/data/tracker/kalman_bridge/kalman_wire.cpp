// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "kalman_wire.hpp"

namespace sand::tracker::kalman {

  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w) { return wire_geometry(w.head, w.tail); }

  located_hit make_located_hit(sand::tracker::tracker_hits_index key, const sand::tracker::tracker_hits& hits,
                               const sand::geoinfo::tracker_info& tracker) {
    auto const& h = hits[key.get()];
    auto const& w = tracker.wire_at(h.channel());
    return {key.get(),
            to_wire_geometry(w),
            &w,
            w.max_radius,
            h.tdc(),
            h.crossing_interval().earliest(),
            h.crossing_interval().latest(),
            tracker.place(w)};
  }

} // namespace sand::tracker::kalman
