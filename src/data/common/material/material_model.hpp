#pragma once

#include <material/material_properties.hpp>

#include <common/sand.h>

#include <vector>

/**
 * @file material_model.hpp
 * @brief The interface to the material crossed by a track, sand::material_model. See
 * src/data/common/material/README.md.
 */

namespace sand {

  /**
   * @brief Whether a layer centre belongs to the propagation from z_from to z_to, with the convention of
   * sand::material_model::crossed_layers().
   * @param z_layer   Layer centre [mm]
   * @param z_from    Starting plane [mm]
   * @param z_to      Target plane [mm]
   * @param direction Direction of motion along z: +1 or -1
   * @return true if z_layer is in (lo, hi] for direction = +1, in [lo, hi) for direction = -1, with lo and hi the
   *         smaller and larger of z_from and z_to; false if z_from == z_to.
   */
  bool layer_in_interval(double z_layer, double z_from, double z_to, int direction);

  /// The material crossed by a track between two planes perpendicular to z. Immutable, so its users share it.
  class material_model {
   public:
    virtual ~material_model();

    /**
     * @brief Layers crossed between the plane of position and z_target.
     * @param position  Starting position [mm], global frame
     * @param direction Direction of motion of the particle, (tx, ty, 1) towards +z and (-tx, -ty, -1) towards -z. It is
     *                  not the direction of the propagation, which goes from position to z_target
     * @param z_target  Target plane [mm]
     * @return The layers whose centre lies between the two planes, ordered from position.z() towards z_target
     *
     * A layer centred on one of the planes belongs to the segment that reaches that plane along the motion
     * (layer_in_interval()). A propagation and its reverse therefore cross the same layers, and none is counted twice.
     */
    virtual std::vector<material_layer> crossed_layers(const pos_3d& position, const dir_3d& direction,
                                                       double z_target) const = 0;

    /**
     * @brief Radiation lengths crossed along a straight line from the plane of position to z_target.
     *
     * Same arguments as crossed_layers().
     * @return Sum over the crossed layers of L / X0, with L = thickness * sqrt(1 + tx^2 + ty^2) the path in the layer
     */
    double radiation_lengths(const pos_3d& position, const dir_3d& direction, double z_target) const;
  };

} // namespace sand
