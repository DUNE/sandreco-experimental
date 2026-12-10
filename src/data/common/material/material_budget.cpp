/**
 * @file
 * @brief Implementation of @ref sand::material_budget, @ref sand::material_probe and
 *        @ref sand::fixed_material_budget.
 */

#include <material/material_budget.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>

namespace sand {

  bool layer_in_interval(double z_layer, double z_from, double z_to, int direction) {
    if (z_from == z_to) {
      return false;
    }
    double const lo = std::min(z_from, z_to);
    double const hi = std::max(z_from, z_to);
    return direction > 0 ? (z_layer > lo && z_layer <= hi) : (z_layer >= lo && z_layer < hi);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // material_budget

  material_budget::lookup_state::~lookup_state() = default;

  material_budget::~material_budget() = default;

  std::unique_ptr<material_budget::lookup_state> material_budget::make_lookup_state() const { return nullptr; }

  double material_budget::thickness(lookup_state* st, const pos_3d& position, double tx, double ty, int direction,
                                    double z_from, double z_to) const {
    double const dz = z_from - position.z();
    pos_3d const start(position.x() + tx * dz, position.y() + ty * dz, z_from);
    double const path_factor = std::sqrt(1. + tx * tx + ty * ty);
    double total             = 0.;
    for (auto const& l : crossed_layers(st, start, tx, ty, direction, z_to)) {
      total += l.thickness * path_factor / l.material.radiation_length;
    }
    return total;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // material_probe

  material_probe::material_probe()  = default;
  material_probe::~material_probe() = default;

  material_probe::material_probe(const material_budget& b) : m_budget(&b), m_state(b.make_lookup_state()) {}

  material_probe::material_probe(material_probe&& other) noexcept
    : m_budget(std::exchange(other.m_budget, nullptr)), m_state(std::move(other.m_state)) {}

  material_probe& material_probe::operator= (material_probe&& other) noexcept {
    if (this != &other) {
      m_budget = std::exchange(other.m_budget, nullptr);
      m_state  = std::move(other.m_state);
    }
    return *this;
  }

  std::vector<material_layer> material_probe::crossed_layers(const pos_3d& position, double tx, double ty,
                                                             int direction, double z_target) {
    if (!m_budget) {
      UFW_ERROR("sand::material_probe: unbound probe; bind it to a material budget with "
                "sand::material_probe(const sand::material_budget&) before the first query (z = {} mm).",
                position.z());
    }
    return m_budget->crossed_layers(m_state.get(), position, tx, ty, direction, z_target);
  }

  double material_probe::thickness(const pos_3d& position, double tx, double ty, int direction, double z_from,
                                   double z_to) {
    if (!m_budget) {
      UFW_ERROR("sand::material_probe: unbound probe; bind it to a material budget with "
                "sand::material_probe(const sand::material_budget&) before the first query (z = {} mm).",
                z_from);
    }
    return m_budget->thickness(m_state.get(), position, tx, ty, direction, z_from, z_to);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // fixed_material_budget

  fixed_material_budget::fixed_material_budget(std::vector<material_layer> layers) : m_layers(std::move(layers)) {
    std::sort(m_layers.begin(), m_layers.end(),
              [](const material_layer& a, const material_layer& b) { return a.z < b.z; });
  }

  std::vector<material_layer> fixed_material_budget::crossed_layers(lookup_state*, const pos_3d& position, double,
                                                                    double, int direction, double z_target) const {
    std::vector<material_layer> out;
    double const z = position.z();
    auto const in  = [&](const material_layer& l) { return layer_in_interval(l.z, z, z_target, direction); };
    if (z_target >= z) {
      std::copy_if(m_layers.begin(), m_layers.end(), std::back_inserter(out), in);
    } else {
      std::copy_if(m_layers.rbegin(), m_layers.rend(), std::back_inserter(out), in);
    }
    return out;
  }

  std::string fixed_material_budget::description() const {
    return fmt::format("fixed material budget, {} layers", m_layers.size());
  }

} // namespace sand
