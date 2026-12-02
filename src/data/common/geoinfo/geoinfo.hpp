#pragma once

#include <common/sand.h>
#include <magnetic_field/magnetic_field.hpp>

#include <ufw/config.hpp>

#include <memory>

namespace sand {

  /**
   * Implementation guide: all members that belong to a specific subdetector go in its _info class.
   * Keep only general purpose members in the main class, and keep the value of any configuration parameter.
   */
  class geoinfo : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    class subdetector_info;
    class ecal_info;
    class grain_info;
    class tracker_info;
    class drift_info;
    class generic_drift_info;
    class stt_info;
    class position_info;

    /// Thrown by field(), field_at() and make_field_probe() when the configuration has no "field_model" key.
    class field_not_configured : public ufw::exception {
     public:
      field_not_configured()
        : ufw::exception("sand::geoinfo: no magnetic field configured. Add \"field_model\" : {{ \"type\" : "
                         "\"uniform\", \"value\" : [Bx, By, Bz] }} (T) to the sand::geoinfo configuration.") {}
    };

   private:
    class invalid_geo_id : public ufw::exception {
     public:
      invalid_geo_id(geo_id g) : ufw::exception("GUID {:x} is not a valid identifier.", g.raw) {}
    };

   public:
    explicit geoinfo(const ufw::config&);

    position_info get_info(const pos_3d&);

    ~geoinfo();

    const ecal_info& ecal() const {
      if (!m_ecal) {
        init_ecal();
      }
      return *m_ecal;
    }

    const grain_info& grain() const {
      if (!m_grain) {
        init_grain();
      }
      return *m_grain;
    }

    const tracker_info& tracker() const {
      if (!m_tracker) {
        init_tracker();
      }
      return *m_tracker;
    }

    /**
     * @name Magnetic field
     *
     * geoinfo owns the magnetic field of the job, a sand::magnetic_field configured by the "field_model" key of the
     * geoinfo configuration (see magnetic_field::create() and docs/geoinfo.md): `{ "type" : "uniform", "value" : [Bx,
     * By, Bz] }`, a uniform field in T. Without the key there is no field and field(), field_at() and
     * make_field_probe() throw field_not_configured; nothing else changes. The former name of the key, "field", is
     * rejected as an unknown key when geoinfo is built.
     *
     * Positions are in mm in the global frame of the geometry loaded by sand::root_tgeomanager; fields are in tesla.
     * The field types (sand::magnetic_field, sand::uniform_field, sand::field_probe) are in the sand_magnetic_field
     * library, magnetic_field/magnetic_field.hpp; see src/data/common/magnetic_field/README.md.
     *
     * \par Threads
     * geoinfo is shared by all modules and keeps no lookup state for the field. A caller doing repeated lookups keeps
     * a field_probe: one per caller and per thread.
     * @{
     */

    /// Whether a field is configured
    bool has_field() const { return static_cast<bool>(m_field); }

    /**
     * @brief The configured field.
     * @throws field_not_configured if there is no "field_model" key
     */
    const magnetic_field& field() const;

    /**
     * @brief Magnetic field [T] at a global position [mm].
     *
     * @throws field_not_configured if there is no "field_model" key
     */
    dir_3d field_at(const pos_3d& p) const;

    /**
     * @brief A new probe for fast field lookups, to be kept by the caller (see field_probe).
     * @throws field_not_configured if there is no "field_model" key
     */
    field_probe make_field_probe() const;
    /// @}

    geo_id id(const geo_path&) const;

    geo_path path(geo_id) const;

   private:
    void init_ecal() const;
    void init_grain() const;
    void init_tracker() const;

   private:
    friend class subdetector_info;
    friend class ecal_info;
    friend class grain_info;
    friend class tracker_info;
    friend class drift_info;
    friend class generic_drift_info;
    friend class stt_info;
    friend class position_info;

   private:
    mutable std::shared_ptr<grain_info> m_grain;
    mutable std::shared_ptr<ecal_info> m_ecal;
    mutable std::shared_ptr<tracker_info> m_tracker;
    geo_path m_root_path;
    ufw::config m_grain_cfg;
    ufw::config m_ecal_cfg;
    ufw::config m_tracker_cfg;
    subdetector_t m_tracker_type = NONE;
    std::unique_ptr<const magnetic_field> m_field; ///< Magnetic field, null if not configured

    const geo_path& root_path() const { return m_root_path; }

   public:
    static bool getXYLineSegmentIntersection(const pos_3d& v1, const pos_3d& v2, const pos_3d& p, const dir_3d& dir,
                                             pos_3d& intersection_point);

    static std::vector<pos_3d> getXYLinePolygonIntersections(const std::vector<pos_3d>& polygon,
                                                             const pos_3d& line_point, const dir_3d& line_dir);
  };

} // namespace sand

UFW_DECLARE_COMPLEX_DATA(sand::geoinfo);
