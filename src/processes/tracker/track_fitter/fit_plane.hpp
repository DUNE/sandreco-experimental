#pragma once

#include <geoinfo/tracker_info.hpp>
#include <tracker/wire_hit.h>
#include <tracker/wire_side.h>

#include <vector>

namespace sand::tracker {

  /// A hit in the fit of a track. The track passes on one side of the wire, but which one is not known: each side has a
  /// weight, the probability that the track passes there.
  struct fit_hit {
    tracker_hits_index key;
    const geoinfo::tracker_info::wire* wire; ///< Not owned
    double tdc;                              ///< [ns]
    double variance;                         ///< Of the TDC [ns^2]
    double weight_left;
    double weight_right;

    double weight(wire_side side) const { return side == wire_side::left ? weight_left : weight_right; }
  };

  /// The hits of a track on one plane of wires.
  struct fit_plane {
    double z; ///< [mm]
    std::vector<fit_hit> hits;
  };

} // namespace sand::tracker
