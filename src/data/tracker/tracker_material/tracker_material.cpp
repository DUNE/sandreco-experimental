#include <tracker_material/station_layers.hpp>
#include <tracker_material/tracker_material.hpp>

#include <geoinfo/geoinfo.hpp>
#include <material/material_map.hpp>

#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/utils.hpp>

#include <string_view>
#include <utility>
#include <vector>

namespace sand::tracker {

  namespace {
    constexpr std::string_view s_name = "sand::tracker::tracker_material";

    enum class material_type { stations, none };
  } // namespace

  tracker_material::tracker_material(const ufw::config& cfg) {
    namespace su = sand::utils;
    su::known_keys(cfg, s_name, {"type"});
    auto const type = su::choice<material_type>(cfg, s_name, "type",
                                                {{"stations", material_type::stations}, {"none", material_type::none}});

    std::vector<material_layer> layers;
    if (type == material_type::stations) {
      auto& context = *ufw::context::current();
      layers        = station_layers(context.instance<geoinfo>().tracker(), context.instance<material_table>());
    }
    UFW_INFO("{}: {} layers.", s_name, layers.size());
    m_model = std::make_unique<material_map>(std::move(layers));
  }

} // namespace sand::tracker
