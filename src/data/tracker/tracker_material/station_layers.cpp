#include <tracker_material/station_layers.hpp>

#include <ufw/utils.hpp>

namespace sand::tracker {

  material_layer with_properties(const geoinfo::tracker_info::material_layer& layer, const material_table& table) {
    auto const* const properties = table.find(layer.material);
    if (!properties) {
      UFW_ERROR("Material '{}' of the tracker layer at z = [{}, {}] mm is not in sand::material_table.", layer.material,
                layer.z_min, layer.z_max);
    }
    if (!(layer.thickness() > 0.)) {
      UFW_ERROR("The tracker layer of '{}' at z = [{}, {}] mm has thickness {} mm; it must be positive.",
                layer.material, layer.z_min, layer.z_max, layer.thickness());
    }
    // Exact equality: both numbers come from the same TGeoMaterial
    if (layer.radiation_length != properties->radiation_length) {
      UFW_ERROR("Material '{}' has X0 = {} mm in the tracker layer at z = [{}, {}] mm and {} mm in "
                "sand::material_table: the two do not describe the same geometry.",
                layer.material, layer.radiation_length, layer.z_min, layer.z_max, properties->radiation_length);
    }
    return {0.5 * (layer.z_min + layer.z_max), layer.thickness(), *properties};
  }

  std::vector<material_layer> station_layers(const geoinfo::tracker_info& tracker, const material_table& table) {
    std::vector<material_layer> layers;
    for (auto const& station : tracker.stations()) {
      for (auto const& layer : station->layers) {
        layers.push_back(with_properties(layer, table));
      }
    }
    return layers;
  }

} // namespace sand::tracker
