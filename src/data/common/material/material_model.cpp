#include <material/material_model.hpp>

#include <algorithm>
#include <cmath>

namespace sand {

  bool layer_in_interval(double z_layer, double z_from, double z_to, int direction) {
    if (z_from == z_to) {
      return false;
    }
    double const lo = std::min(z_from, z_to);
    double const hi = std::max(z_from, z_to);
    return direction > 0 ? (z_layer > lo && z_layer <= hi) : (z_layer >= lo && z_layer < hi);
  }

  material_model::~material_model() = default;

  double material_model::radiation_lengths(const pos_3d& position, const dir_3d& direction, double z_target) const {
    double const tx          = direction.x() / direction.z();
    double const ty          = direction.y() / direction.z();
    double const path_factor = std::sqrt(1. + tx * tx + ty * ty);
    double total             = 0.;
    for (auto const& l : crossed_layers(position, direction, z_target)) {
      total += l.thickness * path_factor / l.material.radiation_length;
    }
    return total;
  }

} // namespace sand
