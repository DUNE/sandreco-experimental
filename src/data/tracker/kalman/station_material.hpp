#pragma once

#include <material/material_budget.hpp>
#include <material/material_properties.hpp>
#include <material/material_table.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

#include <string>
#include <vector>

/**
 * @file station_material.hpp
 * @brief Material of the tracker stations for the tracker Kalman filter, built from the layers of
 *        sand::geoinfo::tracker_info and the properties of sand::material_table. Part of the engine layer
 *        (sand_tracker_kalman_engine).
 *
 * See docs/kalman_filter.md, section "2.10 Material effects", "Material of the tracker stations".
 */

namespace sand::tracker::kalman {

  /**
   * @brief Material of the tracker stations: the layers of every station of sand::geoinfo::tracker_info, with the
   * properties of their material from sand::material_table.
   *
   * At construction every geoinfo::tracker_info::material_layer of every station becomes a sand::material_layer with
   * centre z = (z_min + z_max) / 2, thickness z_max - z_min, and the sand::material_properties that
   * sand::material_table gives for its material name, as they are (the table and the layer agree on units, see
   * src/data/common/material/README.md). The layers of all stations are kept in one list sorted by z. Neither the
   * tracker description nor the table is referenced after construction.
   *
   * The layers are those of geoinfo, one per volume crossed along the sampling line of each station: they are not
   * merged or simplified (the STT radiator stations have about 230 layers each, see
   * docs/geoinfo_tracker_materials.md).
   *
   * \par What is not described
   * - The gaps between stations: geoinfo samples the material inside the station boxes only, so there are no layers
   *   between two stations (nor upstream of the first or downstream of the last).
   * - x and y: the layers cover the whole plane, as sand::fixed_material_budget. A track outside the transverse extent
   *   of a station still crosses its layers.
   *
   * \par Threads
   * No lookup state (make_lookup_state() returns nullptr, the default) and immutable after construction: one object
   * can be shared by all the probes of a job, in any thread.
   */
  class station_material_budget : public sand::material_budget {
   public:
    /**
     * @brief The layers of all the stations of tracker, with the properties of table.
     * @param tracker The stations and their layers (geometry only)
     * @param table   The properties of the materials of the geometry
     * @throws ufw::exception if a layer has a material that is not in the table (the message names the material and
     *         gives the z of the layer), a thickness that is not positive, or a radiation length different from that of the table
     *         for the same material (the two come from the same TGeoMaterial, so a difference means that the tracker
     *         and the table do not describe the same geometry)
     */
    station_material_budget(const geoinfo::tracker_info& tracker, const sand::material_table& table);

    /**
     * @brief The given layers, with the properties of table: the constructor above with the layers of all the
     * stations, collected in one list.
     * @param layers The layers, in any order
     * @param table  The properties of the materials of the geometry
     * @throws ufw::exception as the constructor above
     */
    station_material_budget(const std::vector<geoinfo::tracker_info::material_layer>& layers,
                            const sand::material_table& table);

    /**
     * @brief Layers crossed between the plane of position and z_target: see sand::material_budget::crossed_layers().
     *
     * Only position.z(), direction and z_target are used. The layers in the interval are found by binary search on
     * the sorted centres, then the interval rule of sand::layer_in_interval() is applied. A layer is a thin scatterer
     * at its centre: a layer whose slab contains one end of the interval (crossed only in part) is returned whole if
     * its centre is in the interval, and not at all otherwise.
     */
    std::vector<sand::material_layer> crossed_layers(lookup_state* st, const pos_3d& position, double tx, double ty,
                                                     int direction, double z_target) const override;

    /// "stations (N layers)"
    std::string description() const override;

    /// All the layers of all the stations, sorted by increasing z
    const std::vector<sand::material_layer>& layers() const { return m_layers; }

   private:
    std::vector<sand::material_layer> m_layers; ///< Sorted by increasing centre z
  };

} // namespace sand::tracker::kalman
