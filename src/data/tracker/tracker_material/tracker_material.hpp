#pragma once

#include <material/material_model.hpp>

#include <common/data.h>
#include <ufw/config.hpp>

#include <memory>

/**
 * @file tracker_material.hpp
 * @brief The global with the material crossed by the tracks in the tracker.
 */

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_material
   *
   * \brief The material crossed by the tracks in the tracker.
   *
   * \par Configuration
   * | Key    | Type     | Description                                                                           |
   * |--------|----------|---------------------------------------------------------------------------------------|
   * | `type` | `string` | `"stations"`: the layers of the stations of sand::geoinfo; `"none"`: no material       |
   *
   * The key is required, and an unknown key is an error. `"stations"` needs sand::material_table in "globals".
   *
   * \code{.json}
   * "sand::tracker::tracker_material" : { "type" : "stations" }
   * \endcode
   *
   * See docs/kalman/propagation.md, section "Material models".
   */
  class tracker_material : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Build the material of the configuration.
     * @throws std::invalid_argument on an invalid configuration
     * @throws ufw::exception if a layer of the stations does not agree with sand::material_table
     */
    explicit tracker_material(const ufw::config& cfg);

    /// The material; for `"none"`, one without layers
    const material_model& model() const { return *m_model; }

   private:
    std::unique_ptr<const material_model> m_model; ///< Never null
  };

} // namespace sand::tracker

UFW_DECLARE_COMPLEX_DATA(sand::tracker::tracker_material);
