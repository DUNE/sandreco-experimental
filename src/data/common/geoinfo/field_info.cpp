/**
 * @file
 * @brief Implementation of the magnetic field of @ref sand::geoinfo (uniform field) and of
 *        @ref sand::geoinfo::field_probe.
 */

#include <geoinfo/field_info.hpp>

#include <ufw/config.hpp>
#include <ufw/utils.hpp>

#include <utility>

namespace sand {

  // ---------------------------------------------------------------------------------------------------------------
  // field_info

  geoinfo::field_info::~field_info() = default;

  std::unique_ptr<const geoinfo::field_info> geoinfo::field_info::create(const ufw::json& f) {
    if (!f.is_array() || f.size() != 3 || !f[0].is_number() || !f[1].is_number() || !f[2].is_number()) {
      UFW_ERROR("sand::geoinfo: 'field' must be an array [Bx, By, Bz] of three numbers in T, got {}.", f.dump());
    }
    return std::make_unique<uniform_field>(dir_3d(f[0].get<double>(), f[1].get<double>(), f[2].get<double>()));
  }

  // ---------------------------------------------------------------------------------------------------------------
  // uniform_field

  std::string geoinfo::uniform_field::description() const {
    return fmt::format("uniform field ({}, {}, {}) T", m_b.X(), m_b.Y(), m_b.Z());
  }

  // ---------------------------------------------------------------------------------------------------------------
  // field_probe

  geoinfo::field_probe::field_probe()  = default;
  geoinfo::field_probe::~field_probe() = default;

  geoinfo::field_probe::field_probe(const field_info& f) : m_field(&f) {}

  geoinfo::field_probe::field_probe(field_probe&& other) noexcept : m_field(std::exchange(other.m_field, nullptr)) {}

  geoinfo::field_probe& geoinfo::field_probe::operator= (field_probe&& other) noexcept {
    if (this != &other) {
      m_field = std::exchange(other.m_field, nullptr);
    }
    return *this;
  }

  dir_3d geoinfo::field_probe::field_at(const pos_3d& p) {
    if (!m_field) {
      UFW_ERROR("sand::geoinfo::field_probe: unbound probe; obtain one from sand::geoinfo::make_field_probe().");
    }
    return m_field->at(p);
  }

} // namespace sand
