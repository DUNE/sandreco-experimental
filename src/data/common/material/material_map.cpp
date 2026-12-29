#include <material/material_map.hpp>

#include <algorithm>
#include <iterator>
#include <utility>

namespace sand {

  material_map::material_map(std::vector<material_layer> layers) : m_layers(std::move(layers)) {
    std::stable_sort(m_layers.begin(), m_layers.end(),
                     [](const material_layer& a, const material_layer& b) { return a.z < b.z; });
  }

  std::vector<material_layer> material_map::crossed_layers(const pos_3d& position, const dir_3d& direction,
                                                           double z_target) const {
    double const z = position.z();
    int const sign = direction.z() > 0. ? +1 : -1;
    // The layers between the planes, both included: layer_in_interval() then decides on those centred on a plane
    auto const first = std::lower_bound(m_layers.begin(), m_layers.end(), std::min(z, z_target),
                                        [](const material_layer& l, double value) { return l.z < value; });
    auto const last  = std::upper_bound(first, m_layers.end(), std::max(z, z_target),
                                        [](double value, const material_layer& l) { return value < l.z; });
    std::vector<material_layer> crossed;
    std::copy_if(first, last, std::back_inserter(crossed),
                 [&](const material_layer& l) { return layer_in_interval(l.z, z, z_target, sign); });
    if (z_target < z) {
      std::reverse(crossed.begin(), crossed.end());
    }
    return crossed;
  }

} // namespace sand
