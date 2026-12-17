/**
 * @file
 * @brief Implementation of @ref sand::magnetic_field (uniform field) and of @ref sand::field_probe.
 */

#include <magnetic_field/magnetic_field.hpp>

#include <ufw/config.hpp>
#include <ufw/utils.hpp>

#include <initializer_list>
#include <utility>

namespace sand {

  namespace {

    /// Expected form of the "field_model" configuration, for the error messages
    constexpr char const* expected_field = R"({ "type" : "uniform", "value" : [Bx, By, Bz] } (T))";

    /// Values accepted for "field_model.type", for the error messages; keep in sync with the branches of create()
    constexpr char const* accepted_types = R"("uniform")";

    /// Throw if the "field_model" object f of the given type has a key not in keys, or lacks one of them.
    void check_keys(const ufw::json& f, const std::string& type, std::initializer_list<char const*> keys) {
      for (auto const& item : f.items()) {
        bool known = false;
        for (auto const k : keys) {
          known = known || item.key() == k;
        }
        if (!known) {
          UFW_ERROR("sand::magnetic_field: unknown key '{}' in 'field_model' of type \"{}\"; expected {}, got {}.",
                    item.key(), type, expected_field, f.dump());
        }
      }
      for (auto const k : keys) {
        if (!f.contains(k)) {
          UFW_ERROR("sand::magnetic_field: missing key '{}' in 'field_model' of type \"{}\"; expected {}, got {}.", k,
                    type, expected_field, f.dump());
        }
      }
    }

  } // namespace

  // ---------------------------------------------------------------------------------------------------------------
  // magnetic_field

  magnetic_field::~magnetic_field() = default;

  std::unique_ptr<const magnetic_field> magnetic_field::create(const ufw::json& f) {
    // Checked in order: the form, the type, the keys of the type, their values
    if (!f.is_object()) {
      UFW_ERROR("sand::magnetic_field: 'field_model' must be an object {}, got {}.", expected_field, f.dump());
    }
    if (!f.contains("type")) {
      UFW_ERROR("sand::magnetic_field: missing key 'type' in 'field_model'; expected {}, got {}.", expected_field,
                f.dump());
    }
    auto const& type = f.at("type");
    if (!type.is_string()) {
      UFW_ERROR("sand::magnetic_field: 'field_model.type' must be a string, one of {}; expected {}, got {}.",
                accepted_types, expected_field, type.dump());
    }

    // One branch per type, each with its own keys; a new type is a new branch and an entry of accepted_types
    if (type == "uniform") {
      check_keys(f, "uniform", {"type", "value"});
      auto const& v = f.at("value");
      if (!v.is_array() || v.size() != 3 || !v[0].is_number() || !v[1].is_number() || !v[2].is_number()) {
        UFW_ERROR("sand::magnetic_field: 'field_model.value' must be an array [Bx, By, Bz] of three numbers in T; "
                  "expected {}, got {}.",
                  expected_field, v.dump());
      }
      return std::make_unique<uniform_field>(dir_3d(v[0].get<double>(), v[1].get<double>(), v[2].get<double>()));
    }

    UFW_ERROR("sand::magnetic_field: unknown 'field_model.type' {}; accepted types: {}; expected {}, got {}.",
              type.dump(), accepted_types, expected_field, f.dump());
  }

  // ---------------------------------------------------------------------------------------------------------------
  // uniform_field

  std::string uniform_field::description() const {
    return fmt::format("uniform field ({}, {}, {}) T", m_b.X(), m_b.Y(), m_b.Z());
  }

  // ---------------------------------------------------------------------------------------------------------------
  // field_probe

  field_probe::field_probe()  = default;
  field_probe::~field_probe() = default;

  field_probe::field_probe(const magnetic_field& f) : m_field(&f) {}

  field_probe::field_probe(field_probe&& other) noexcept : m_field(std::exchange(other.m_field, nullptr)) {}

  field_probe& field_probe::operator= (field_probe&& other) noexcept {
    if (this != &other) {
      m_field = std::exchange(other.m_field, nullptr);
    }
    return *this;
  }

  dir_3d field_probe::field_at(const pos_3d& p) {
    if (!m_field) {
      UFW_ERROR("sand::field_probe: unbound probe; obtain one from sand::geoinfo::make_field_probe().");
    }
    return m_field->at(p);
  }

} // namespace sand
