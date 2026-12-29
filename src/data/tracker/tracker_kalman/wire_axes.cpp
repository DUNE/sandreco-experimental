#include "wire_axes.hpp"

namespace sand::tracker::kalman {

  wire_axes axes_of(const geoinfo::tracker_info::wire& wire) {
    sand::dir_3d const direction = wire.direction();
    double const length          = direction.Rho();
    // Divided component by component: dir_3d / a multiplies by 1 / a, which rounds differently
    double const ux = direction.x() / length;
    double const uy = direction.y() / length;
    return {ux, uy, -uy, ux};
  }

} // namespace sand::tracker::kalman
