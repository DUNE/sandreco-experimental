#pragma once

#include <geoinfo/tracker_info.hpp>

/**
 * @file wire_axes.hpp
 * @brief The directions along and across a wire, in the plane of the wire.
 */

namespace sand::tracker::kalman {

  /// The unit vectors u = (ux, uy), along the wire from head to tail, and n = z x u = (-uy, ux), normal to it. The
  /// distance of a track from the wire is positive on the side of n.
  struct wire_axes {
    double ux; ///< x component of u
    double uy; ///< y component of u
    double nx; ///< x component of n
    double ny; ///< y component of n
  };

  /**
   * @brief The axes of a wire.
   * @pre The wire lies in a plane of constant z and its length is not zero, as sand::geoinfo guarantees
   */
  wire_axes axes_of(const geoinfo::tracker_info::wire& wire);

} // namespace sand::tracker::kalman
