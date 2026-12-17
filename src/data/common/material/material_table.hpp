#pragma once

#include <material/material_properties.hpp>

#include <common/sand.h>

#include <ufw/config.hpp>
#include <ufw/data.hpp>
#include <ufw/utils.hpp>

#include <cstddef>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

/**
 * @file material_table.hpp
 * @brief Properties of every material of the geometry of the job, with the mean excitation energy and the density
 *        effect parameters from Geant4 (sand::material_table).
 *
 * See src/data/common/material/README.md.
 */

namespace sand {

  /**
   * @brief Read-only table of the properties of every material of the geometry, keyed by the material name.
   *
   * Built once, as a global of the job (`"sand::material_table" : {}` in "globals", with sand::root_tgeomanager), from
   * the materials of the geometry (sand::root_tgeomanager::materials()). The properties are those that Geant4 used in
   * the simulation: the GDML of SAND defines every material by its composition, under its own name, so Geant4
   * computed I and the Sternheimer parameters from that composition, and the table does the same.
   *  - Density, radiation length and <Z/A> come from the TGeoMaterial: the density from the Geant4 internal units of
   *    the edep-sim geometries (`CLHEP::g / CLHEP::cm3`), X0 in mm, <Z/A> from the components with their mass
   *    fractions.
   *  - I and the Sternheimer parameters come from Geant4 (G4IonisParamMat), for a G4Material built from the
   *    composition of the TGeoMaterial:
   *    - NIST elements of natural abundance (G4NistManager::FindOrBuildElement()), each with the sum of the mass
   *      fractions of its isotopes;
   *    - the density and the state of the TGeoMaterial;
   *    - the temperature and pressure that the Geant4 GDML reader gives a material without them (STP).
   *
   * No physical number is written in the code. A material described badly is corrected in the GDML, for the
   * simulation and the reconstruction together.
   *
   * \par Geant4 materials
   * The G4Materials built here are named `sand_material_table/<name>`, so that they do not collide with the materials
   * of the same names that other parts of a job (the GRAIN Geant4 geometry) build from the GDML. Geant4 looks up
   * tabulated density effect parameters and I by material name (G4DensityEffectData): no tabulated name starts with
   * the prefix, so the material behaves as that of the GDML, whose names are not tabulated either. A geometry name
   * that is tabulated would have used the table in the simulation: the table warns about it (none in SAND).
   *
   * The material registry of Geant4 is global to the process and a material cannot be built twice with the same
   * name, so the table is built only once per process, when the global data is created; a second construction throws.
   *
   * \par Vacua
   * For a gas of very low density (in SAND only Vac, 1.2e-11 g/cm3) Geant4 gives Sternheimer parameters with
   * x0 >= x1, outside the range of its recipe; the table stores no density effect correction for it
   * (density_effect{}, density_effect::enabled() false), as Geant4 does below beta gamma = 10^x0, and logs it.
   *
   * After construction the object is never modified, so it can be read from any process without locks.
   *
   * Configuration: an empty object `{}`; any key is rejected.
   */
  class material_table : public ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /// Thrown by at() for a name that is not in the table.
    class unknown_material : public ufw::exception {
     public:
      /// @param name The name that was not found
      explicit unknown_material(const std::string& name)
        : exception("Material '{}' is not in the material table (the materials of the geometry of the job).", name) {}
    };

    /**
     * @brief Builds the table from the geometry of the job.
     * @param cfg An empty object; any key is an error
     * @throws ufw::exception on a configuration with keys, on a geometry material that Geant4 cannot describe (mass
     *         fractions outside [0, 1] or not summing to 1, non-positive density, duplicated name), or if the table
     *         was already built in this process (see Geant4 materials above)
     */
    explicit material_table(const ufw::config& cfg);

    /// @return the properties of the material; throws unknown_material if it is not in the table.
    [[nodiscard]] const material_properties& at(const std::string& name) const;

    /// @return the properties of the material, or nullptr if it is not in the table.
    [[nodiscard]] const material_properties* find(const std::string& name) const;

    /// @return the number of materials, that of the geometry of the job.
    [[nodiscard]] std::size_t size() const noexcept { return m_entries.size(); }

    /// @return the names of the materials, in the order of the geometry.
    [[nodiscard]] std::vector<std::string> names() const;

    /// Prefix of the names of the G4Materials built by the table: "sand_material_table/"
    static constexpr std::string_view s_geant4_prefix = "sand_material_table/";

   private:
    std::vector<material_properties> m_entries;           ///< In the order of the geometry
    std::unordered_map<std::string, std::size_t> m_index; ///< Name to position in m_entries
  };

} // namespace sand

UFW_DECLARE_COMPLEX_DATA(sand::material_table);
