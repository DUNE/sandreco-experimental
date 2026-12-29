#pragma once

namespace sand::tracker {

  /// Direction of motion of a particle along z: the sign of p_z.
  enum class z_direction : int {
    downstream = +1, ///< Towards larger z
    upstream   = -1, ///< Towards smaller z
  };

  /// +1 downstream, -1 upstream
  constexpr int sign(z_direction direction) { return static_cast<int>(direction); }

} // namespace sand::tracker
