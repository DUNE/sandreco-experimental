#pragma once

#include <common/sand.h>

#include <ufw/config.hpp>

#include <memory>
#include <string>

/**
 * @file magnetic_field.hpp
 * @brief The interface of the magnetic field, sand::magnetic_field.
 *
 * Units and frame everywhere in this file: positions in mm in the global frame of the geometry, fields in tesla, as
 * sand::dir_3d vectors. sand::geoinfo owns one field, configured by its "field_model" key (see
 * src/data/common/magnetic_field/README.md).
 */

namespace sand {

  /**
   * @brief Description of a magnetic field, immutable after construction.
   *
   * The only implementation is sand::uniform_field.
   */
  class magnetic_field {
   public:
    /**
     * @name Construction
     * Not copyable: a magnetic_field is built only by create() and by the derived classes, through the protected
     * constructor.
     * @{
     */
    virtual ~magnetic_field(); ///< Virtual: the field is held through a pointer to magnetic_field
    magnetic_field(const magnetic_field&)             = delete;
    magnetic_field& operator= (const magnetic_field&) = delete;
    /// @}

    /// Field [T] at a global position [mm]
    virtual dir_3d at(const pos_3d& p) const = 0;

    /// One-line description of the field, as logged by sand::geoinfo
    virtual std::string description() const = 0;

    /**
     * @brief Build the field described by cfg, the value of the "field_model" key of the sand::geoinfo configuration.
     *
     * The value is an object whose `type` key names the kind of field; the other keys depend on the type:
     *
     * ```json
     * "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
     * ```
     *
     * - `"field_model"` must be an object; any other form, a bare array `[Bx, By, Bz]` included, is an error.
     * - `type` is required and is a string. The only accepted type is `"uniform"`: a sand::uniform_field.
     * - The keys of `"uniform"` are `type` and `value`, both required; `value` is an array of three numbers, the
     *   field in tesla in the global frame. Any other key is an error.
     *
     * The checks are done in this order: form, type, keys of the type, values. Each error message gives the offending
     * value and the expected form.
     *
     * @param cfg Value of the "field_model" key
     * @throws ufw::exception on an invalid configuration
     */
    static std::unique_ptr<const magnetic_field> create(const ufw::json& cfg);

   protected:
    /// For the derived classes (see Construction above)
    magnetic_field() = default;
  };

} // namespace sand
