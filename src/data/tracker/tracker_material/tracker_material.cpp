#include <tracker_material/tracker_material.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <material/material_map.hpp>
#include <material/material_table.hpp>

#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <string_view>
#include <utility>
#include <vector>

namespace sand::tracker {

  namespace {
    constexpr std::string_view s_name = "sand::tracker::tracker_material";

    enum class material_type { map, none };

    /// The layers of all the stations. Nothing describes the gaps between the stations.
    std::vector<material_layer> station_layers(const geoinfo::tracker_info& tracker, const material_table& table) {
      std::vector<material_layer> layers;
      for (auto const& station : tracker.stations()) {
        for (auto const& layer : station->layers) {
          layers.push_back({layer.z_center(), layer.thickness(), table.at(layer.material)});
        }
      }
      return layers;
    }
  } // namespace

  tracker_material::tracker_material(const ufw::config& cfg) {
    namespace su = sand::utils;
    su::known_keys(cfg, s_name, {"type"});
    auto const type =
        su::choice<material_type>(cfg, s_name, "type", {{"map", material_type::map}, {"none", material_type::none}});

    std::vector<material_layer> layers;
    if (type == material_type::map) {
      auto& context = *ufw::context::current();
      layers        = station_layers(context.instance<geoinfo>().tracker(), context.instance<material_table>());
    }
    UFW_INFO("{}: {} layers.", s_name, layers.size());
    m_model = std::make_unique<material_map>(std::move(layers));
  }

} // namespace sand::tracker
