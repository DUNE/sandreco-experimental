#pragma once

#include <common/sand.h>

#include <ufw/config.hpp>

#include <memory>
#include <string>

/**
 * @file magnetic_field.hpp
 * @brief Magnetic field: the field description sand::magnetic_field and the per-caller lookup object
 *        sand::field_probe.
 *
 * Units and frame everywhere in this file: positions in mm in the global frame of the geometry, fields in tesla, as
 * sand::dir_3d vectors. sand::geoinfo owns one field, configured by its "field_model" key (see
 * src/data/common/magnetic_field/README.md).
 */

namespace sand {

  /**
   * @brief Description of a magnetic field, immutable after construction.
   *
   * The only implementation is sand::uniform_field. A position-dependent field can be added as another
   * implementation without changing the code that uses sand::geoinfo::field_at() or sand::field_probe.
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

  /**
   * @brief Field lookup for one caller, bound to a sand::magnetic_field and kept by the caller.
   *
   * The object that owns the field (sand::geoinfo) is shared by all modules and holds no lookup state. A probe is the
   * object a caller keeps and reuses for repeated lookups, for instance along a propagation. For a uniform field it
   * returns the value; a future implementation of sand::magnetic_field can keep its lookup state in the probe (a
   * navigator, a cache) without changing this interface.
   *
   * \par Threads
   * One probe per caller and per thread: a probe must not be used from several threads at once. Keep to this rule
   * even if a probe has no state today.
   *
   * \par Lifetime
   * A probe refers to the field it is bound to and must not outlive the object that owns the field. A
   * default-constructed or moved-from probe is unbound: field_at() throws and operator bool returns false.
   *
   * With sand::geoinfo, which owns the field of the job:
   * ```cpp
   * sand::field_probe m_probe; // a member of the process, unbound
   * ...
   * if (!m_probe) {
   *   m_probe = instance<sand::geoinfo>().make_field_probe();
   * }
   * sand::dir_3d b = m_probe.field_at(p);
   * ```
   */
  class field_probe {
   public:
    /// Unbound probe, to be assigned from sand::geoinfo::make_field_probe()
    field_probe();

    /**
     * @brief Probe for the field f, of which it keeps a reference.
     *
     * Usually obtained through sand::geoinfo::make_field_probe().
     */
    explicit field_probe(const magnetic_field& f);

    ~field_probe();

    /// Move; the source is left unbound
    field_probe(field_probe&&) noexcept;
    /// Move assignment; the source is left unbound
    field_probe& operator= (field_probe&&) noexcept;
    field_probe(const field_probe&)             = delete;
    field_probe& operator= (const field_probe&) = delete;

    /**
     * @brief Field [T] at a global position [mm].
     * @throws ufw::exception if the probe is unbound
     */
    dir_3d field_at(const pos_3d& p);

    /// Whether the probe is bound to a field
    explicit operator bool() const { return m_field != nullptr; }

   private:
    const magnetic_field* m_field = nullptr; ///< The field, null if unbound
  };

} // namespace sand
