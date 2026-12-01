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
   * the materials of the TGeoManager. Each quantity comes from the most faithful source:
   *  - density, radiation length and <Z/A> from the TGeoMaterial, the values used by the simulation: the density from
   *    the Geant4 internal units of the edep-sim geometries (`CLHEP::g / CLHEP::cm3`), X0 in mm, <Z/A> from the
   *    components with their mass fractions;
   *  - the mean excitation energy I and the Sternheimer parameters from Geant4 (G4IonisParamMat), computed for a
   *    G4Material with the density of the geometry, built either from a NIST base material
   *    (G4NistManager::BuildMaterialWithNewDensity()) when the geometry material has a NIST equivalent with the same
   *    composition, or from the composition of the TGeoMaterial (see ionisation_origin).
   *
   * No physical number is written in the code: the only table is that of the names of the NIST equivalents
   * (nist_equivalents()).
   *
   * \par Geant4 materials
   * The G4Materials built here are named `sand_material_table/<name>`, so that they do not collide with the materials
   * of the same names that other parts of a job (the GRAIN Geant4 geometry) build from the GDML. The material
   * registry of Geant4 is global to the process and a material cannot be built twice with the same name, so the table
   * is built only once per process, when the global data is created; a second construction throws.
   *
   * After construction the object is never modified, so it can be read from any process without locks.
   *
   * Configuration: an empty object `{}`; any key is rejected.
   */
  class material_table : public ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /// Where the mean excitation energy and the Sternheimer parameters of a material come from.
    enum class ionisation_origin {
      nist_base,  ///< A G4Material built from the NIST equivalent of nist_equivalents() with the geometry density
      composition ///< A G4Material built from the elements of the TGeoMaterial with the geometry density
    };

    /// A name of the geometry and its NIST equivalent in Geant4.
    struct nist_equivalent {
      std::string_view geometry; ///< Name of the material in the geometry
      std::string_view nist;     ///< Name of the NIST material in Geant4 (G4NistManager)
    };

    /// Thrown by at() and origin() for a name that is not in the table.
    class unknown_material : public ufw::exception {
     public:
      /// @param name The name that was not found
      explicit unknown_material(const std::string& name)
        : exception("Material '{}' is not in the material table (the materials of the geometry of the job).", name) {}
    };

    /**
     * @brief Absolute tolerance on each mass fraction when comparing the composition of a geometry material with its
     * NIST equivalent.
     *
     * The NIST base is used only if both materials have the same elements (Z) and each mass fraction differs by at
     * most this value; otherwise the table warns and uses the composition of the geometry. For a hydrocarbon a change
     * w of the hydrogen fraction changes the Bragg-rule I by about 1.4 w (relative), so 0.005 keeps the difference
     * below 1%, smaller than the uncertainty of the tabulated I values (ICRU Report 37 quotes several percent for
     * compounds); its effect on dE/dx, through ln(I), is below 0.1%.
     */
    static constexpr double s_composition_tolerance = 0.005;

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

    /// @return where I and the Sternheimer parameters of the material come from; throws unknown_material if it is not
    /// in the table.
    [[nodiscard]] ionisation_origin origin(const std::string& name) const;

    /// @return the number of materials, that of the TGeoManager of the job.
    [[nodiscard]] std::size_t size() const noexcept { return m_entries.size(); }

    /// @return the names of the materials, in the order of the TGeoManager.
    [[nodiscard]] std::vector<std::string> names() const;

    /// @return "nist_base" or "composition"
    static std::string_view to_string(ionisation_origin o);

    /// @return the names of the geometry materials that have a NIST equivalent, and that equivalent.
    static const std::vector<nist_equivalent>& nist_equivalents();

    /// Prefix of the names of the G4Materials built by the table: "sand_material_table/"
    static constexpr std::string_view s_geant4_prefix = "sand_material_table/";

   private:
    /// One material of the table
    struct entry {
      material_properties properties; ///< Properties
      ionisation_origin origin;       ///< Where I and the Sternheimer parameters come from
    };

    std::vector<entry> m_entries;                         ///< In the order of the TGeoManager
    std::unordered_map<std::string, std::size_t> m_index; ///< Name to position in m_entries
  };

} // namespace sand

UFW_DECLARE_COMPLEX_DATA(sand::material_table);
