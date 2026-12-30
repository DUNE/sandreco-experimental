#pragma once

namespace sand::tracker {

  /// Side of a wire on which a track passes, seen from +z with the wire pointing from head to tail.
  enum class wire_side : int {
    right = -1, ///< The distance of the track from the wire is negative
    left  = +1, ///< The distance is positive
  };

  /// +1 left, -1 right: the sign of the distance, as tracker_kalman::expected_tdc() takes it
  constexpr int sign(wire_side side) { return static_cast<int>(side); }

} // namespace sand::tracker
