#include <magnetic_field/uniform_field.hpp>

#include <fmt/format.h>

namespace sand {

  std::string uniform_field::description() const {
    return fmt::format("uniform field ({}, {}, {}) T", m_b.X(), m_b.Y(), m_b.Z());
  }

} // namespace sand
