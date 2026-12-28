#pragma once

#include <geoinfo/tracker_info.hpp>
#include <material/material_properties.hpp>
#include <material/material_table.hpp>

#include <vector>

/**
 * @file station_layers.hpp
 * @brief The layers of the tracker stations with the properties of their materials. Not installed.
 */

namespace sand::tracker {

  /**
   * @brief A layer of a station, as a slab at its centre with the properties of its material.
   * @throws ufw::exception if its material is not in the table, its thickness is not positive, or its radiation length
   *         is not the one of the table
   */
  material_layer with_properties(const geoinfo::tracker_info::material_layer& layer, const material_table& table);

  /// The layers of all the stations, one for one. Nothing describes the gaps between the stations.
  std::vector<material_layer> station_layers(const geoinfo::tracker_info& tracker, const material_table& table);

} // namespace sand::tracker
