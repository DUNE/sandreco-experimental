#pragma once

#include <material/material_model.hpp>

#include <vector>

/**
 * @file material_map.hpp
 * @brief The material as a list of layers, sand::material_map.
 */

namespace sand {

  /// The material as a list of layers that cover the whole plane: x, y and the slopes do not matter.
  class material_map : public material_model {
   public:
    /// @param layers The layers, in any order; an empty list is a job without material
    explicit material_map(std::vector<material_layer> layers);

    /// See material_model::crossed_layers(). A layer is crossed whole if its centre is crossed, and not at all
    /// otherwise.
    std::vector<material_layer> crossed_layers(const pos_3d& position, const dir_3d& direction,
                                               double z_target) const override;

   private:
    std::vector<material_layer> m_layers; ///< Sorted by increasing z
  };

} // namespace sand
