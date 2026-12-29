#pragma once

#include <magnetic_field/magnetic_field.hpp>

#include <string>

/**
 * @file uniform_field.hpp
 * @brief The uniform magnetic field, sand::uniform_field.
 */

namespace sand {

  /**
   * @brief The same field everywhere, also outside the magnet and outside the world.
   *
   * Meant for the region inside the magnet, where the tracker and the inner detectors are and the field is uniform
   * to first order. The return yoke has a different field, which is not described.
   */
  class uniform_field : public magnetic_field {
   public:
    /// @param b The field [T]
    explicit uniform_field(const dir_3d& b) : m_b(b) {}

    /// The field [T], whatever the position
    dir_3d at(const pos_3d&) const override { return m_b; }

    /// "uniform field (Bx, By, Bz) T"
    std::string description() const override;

    /// The field [T]
    const dir_3d& value() const { return m_b; }

   private:
    dir_3d m_b; ///< The field [T]
  };

} // namespace sand
