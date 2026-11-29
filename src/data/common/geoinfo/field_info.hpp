#pragma once

#include <geoinfo/geoinfo.hpp>

#include <memory>
#include <string>

/**
 * @file field_info.hpp
 * @brief Magnetic field of sand::geoinfo: the field description sand::geoinfo::field_info and the per-caller lookup
 *        object sand::geoinfo::field_probe.
 *
 * Units and frame everywhere in this file: positions in mm in the global frame of the geometry loaded by
 * sand::root_tgeomanager, fields in tesla, as sand::dir_3d vectors.
 */

namespace sand {

  /**
   * @brief Description of the magnetic field held by sand::geoinfo, immutable after construction.
   *
   * The only implementation is sand::geoinfo::uniform_field. A position-dependent field can be added as another
   * implementation without changing the code that uses sand::geoinfo::field_at() or sand::geoinfo::field_probe.
   */
  class geoinfo::field_info {
   public:
    /**
     * @name Construction
     * Not copyable: a field_info is built only by create() and by the derived classes, through the protected
     * constructor.
     * @{
     */
    virtual ~field_info(); ///< Virtual: the field is held through a pointer to field_info
    field_info(const field_info&)             = delete;
    field_info& operator= (const field_info&) = delete;
    /// @}

    /// Field [T] at a global position [mm]
    virtual dir_3d at(const pos_3d& p) const = 0;

    /// One-line description of the field, as logged by sand::geoinfo
    virtual std::string description() const = 0;

    /**
     * @brief Build the field described by the value of the "field" key of the sand::geoinfo configuration.
     *
     * The value is an object whose `type` key names the kind of field; the other keys depend on the type:
     *
     * ```json
     * "field" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
     * ```
     *
     * - `"field"` must be an object; any other form, a bare array `[Bx, By, Bz]` included, is an error.
     * - `type` is required and is a string. The only accepted type is `"uniform"`: a sand::geoinfo::uniform_field.
     * - The keys of `"uniform"` are `type` and `value`, both required; `value` is an array of three numbers, the
     *   field in tesla in the global frame. Any other key is an error.
     *
     * The checks are done in this order: form, type, keys of the type, values. Each error message gives the offending
     * value and the expected form.
     *
     * @param cfg Value of the "field" key
     * @throws ufw::exception on an invalid configuration
     */
    static std::unique_ptr<const field_info> create(const ufw::json& cfg);

   protected:
    /// For the derived classes (see Construction above)
    field_info() = default;
  };

  /**
   * @brief The same field everywhere, also outside the magnet and outside the world.
   *
   * Meant for the region inside the magnet, where the tracker and the inner detectors are and the field is uniform
   * to first order. The return yoke has a different field, which is not described.
   */
  class geoinfo::uniform_field : public field_info {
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
   * @brief Field lookup for one caller, obtained from sand::geoinfo::make_field_probe() and kept by the caller.
   *
   * sand::geoinfo is shared by all modules and holds no lookup state. A probe is the object a caller keeps and reuses
   * for repeated lookups, for instance along a propagation. For a uniform field it returns the value; a future
   * implementation of sand::geoinfo::field_info can keep its lookup state in the probe (a navigator, a cache)
   * without changing this interface.
   *
   * \par Threads
   * One probe per caller and per thread: a probe must not be used from several threads at once. Keep to this rule
   * even if a probe has no state today.
   *
   * \par Lifetime
   * A probe refers to the field of the sand::geoinfo that made it and must not outlive it. A default-constructed or
   * moved-from probe is unbound: field_at() throws and operator bool returns false.
   */
  class geoinfo::field_probe {
   public:
    /// Unbound probe, to be assigned from sand::geoinfo::make_field_probe()
    field_probe();

    /**
     * @brief Probe for the field f, of which it keeps a reference.
     *
     * Usually obtained through sand::geoinfo::make_field_probe().
     */
    explicit field_probe(const field_info& f);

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
    const field_info* m_field = nullptr; ///< The field, null if unbound
  };

} // namespace sand
