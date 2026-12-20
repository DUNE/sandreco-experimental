#include "kalman_wire.hpp"

namespace sand::tracker::kalman {

  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w) {
    return wire_geometry({w.head.x(), w.head.y(), w.head.z()}, {w.tail.x(), w.tail.y(), w.tail.z()});
  }

} // namespace sand::tracker::kalman
