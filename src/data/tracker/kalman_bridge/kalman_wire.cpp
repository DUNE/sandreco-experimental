// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "kalman_wire.hpp"

namespace sand::tracker::kalman {

  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w) {
    return wire_geometry({w.head.x(), w.head.y(), w.head.z()}, {w.tail.x(), w.tail.y(), w.tail.z()});
  }

  wire_hit make_wire_hit(sand::tracker::tracker_hits_index key, const sand::tracker::tracker_hits& hits,
                         const sand::geoinfo::tracker_info& tracker) {
    auto const& h = hits[key.get()];
    auto const& w = tracker.wire_at(h.channel());
    return {key.get(),      to_wire_geometry(w), &w, w.max_radius, h.tdc(), h.t().earliest(),
            h.t().latest(), tracker.place(w)};
  }

} // namespace sand::tracker::kalman
