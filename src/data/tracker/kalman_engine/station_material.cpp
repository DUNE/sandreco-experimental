/**
 * @file
 * @brief Implementation of @ref sand::tracker::kalman::station_material_budget.
 */

#include <kalman_engine/station_material.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cstddef>
#include <iterator>

namespace sand::tracker::kalman {

  namespace {
    /// The layers of all the stations of tracker, in one list
    std::vector<geoinfo::tracker_info::material_layer> all_layers(const geoinfo::tracker_info& tracker) {
      std::vector<geoinfo::tracker_info::material_layer> out;
      for (auto const& st : tracker.stations()) {
        out.insert(out.end(), st->layers.begin(), st->layers.end());
      }
      return out;
    }
  } // namespace

  station_material_budget::station_material_budget(const geoinfo::tracker_info& tracker,
                                                   const sand::material_table& table)
    : station_material_budget(all_layers(tracker), table) {}

  station_material_budget::station_material_budget(const std::vector<geoinfo::tracker_info::material_layer>& layers,
                                                   const sand::material_table& table) {
    m_layers.reserve(layers.size());
    for (auto const& m : layers) {
      auto const* const props = table.find(m.material);
      if (!props) {
        UFW_ERROR("station_material_budget: material '{}' of the tracker layer at z = [{}, {}] mm is not in "
                  "sand::material_table (the materials of the geometry of the job).",
                  m.material, m.z_min, m.z_max);
      }
      if (!(m.thickness() > 0.)) {
        UFW_ERROR("station_material_budget: the tracker layer of '{}' at z = [{}, {}] mm has thickness {} mm; it "
                  "must be positive.",
                  m.material, m.z_min, m.z_max, m.thickness());
      }
      // Both come from TGeoMaterial::GetRadLen() of the same material: no conversion, exact equality
      if (m.radiation_length != props->radiation_length) {
        UFW_ERROR("station_material_budget: material '{}' has X0 = {} mm in the tracker layer at z = [{}, {}] mm and "
                  "{} mm in sand::material_table: the tracker and the table do not describe the same geometry.",
                  m.material, m.radiation_length, m.z_min, m.z_max, props->radiation_length);
      }
      m_layers.push_back({0.5 * (m.z_min + m.z_max), m.thickness(), *props});
    }
    std::stable_sort(m_layers.begin(), m_layers.end(),
                     [](const sand::material_layer& a, const sand::material_layer& b) { return a.z < b.z; });
  }

  std::vector<sand::material_layer> station_material_budget::crossed_layers(lookup_state*, const pos_3d& position,
                                                                            double, double, int direction,
                                                                            double z_target) const {
    std::vector<sand::material_layer> out;
    double const z = position.z();
    if (z_target == z) {
      return out;
    }
    double const lo = std::min(z, z_target);
    double const hi = std::max(z, z_target);
    // The layers with lo <= centre <= hi; the half-open rule of the direction is applied by layer_in_interval().
    auto const first = std::lower_bound(m_layers.begin(), m_layers.end(), lo,
                                        [](const sand::material_layer& l, double v) { return l.z < v; });
    auto const last =
        std::upper_bound(first, m_layers.end(), hi, [](double v, const sand::material_layer& l) { return v < l.z; });
    auto const keep = [&](const sand::material_layer& l) {
      return sand::layer_in_interval(l.z, z, z_target, direction);
    };
    if (z_target > z) {
      std::copy_if(first, last, std::back_inserter(out), keep);
    } else {
      std::copy_if(std::make_reverse_iterator(last), std::make_reverse_iterator(first), std::back_inserter(out), keep);
    }
    return out;
  }

  std::string station_material_budget::description() const {
    return fmt::format("stations ({} layers)", m_layers.size());
  }

} // namespace sand::tracker::kalman
