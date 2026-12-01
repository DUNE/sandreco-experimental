/**
 * @file
 * @brief Implementation of @ref sand::material_table, the properties of the materials of the geometry, with the mean
 *        excitation energy and the Sternheimer parameters from Geant4.
 */

#include <material/material_table.hpp>

#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/context.hpp>

#include <G4DensityEffectData.hh>
#include <G4IonisParamMat.hh>
#include <G4Material.hh>
#include <G4NistManager.hh>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <TGeoMaterial.h>

#include <cmath>
#include <map>
#include <string>
#include <utility>

namespace sand {

  namespace {

    /// One component of a TGeoMaterial: in the edep-sim geometries an isotope, so several may have the same Z.
    struct component {
      int z;           ///< Atomic number
      double a;        ///< Atomic mass [g/mol]
      double fraction; ///< Mass fraction
    };

    /// The components of a TGeoMaterial, in their order.
    std::vector<component> components(const TGeoMaterial& m) {
      std::vector<component> out;
      if (m.IsMixture()) {
        auto const& mix = static_cast<const TGeoMixture&>(m);
        for (int i = 0; i != mix.GetNelements(); ++i) {
          out.push_back({static_cast<int>(std::lround(mix.GetZmixt()[i])), mix.GetAmixt()[i], mix.GetWmixt()[i]});
        }
      } else {
        out.push_back({static_cast<int>(std::lround(m.GetZ())), m.GetA(), 1.});
      }
      return out;
    }

    /// <Z/A> = sum_i w_i Z_i / A_i over the components [mol/g].
    double z_over_a(const std::vector<component>& comps) {
      double sum = 0.;
      for (auto const& c : comps) {
        sum += c.fraction * c.z / c.a;
      }
      return sum;
    }

    /// Mass fractions by element: the isotopes of the same Z summed.
    std::map<int, double> fractions_by_element(const std::vector<component>& comps) {
      std::map<int, double> out;
      for (auto const& c : comps) {
        out[c.z] += c.fraction;
      }
      return out;
    }

    /// Geant4 state of a ROOT material, so that Geant4 picks the same density effect parametrisation (condensed or
    /// gas) as for the material of the simulation: edep-sim writes the state of the Geant4 material. Undefined lets
    /// Geant4 choose from the density, as it does for a GDML material without state.
    G4State geant4_state(const TGeoMaterial& m) {
      switch (m.GetState()) {
      case TGeoMaterial::kMatStateSolid:
        return kStateSolid;
      case TGeoMaterial::kMatStateLiquid:
        return kStateLiquid;
      case TGeoMaterial::kMatStateGas:
        return kStateGas;
      default:
        return kStateUndefined;
      }
    }

    /**
     * @brief Sternheimer parameters of a Geant4 material.
     * @param ion     Ionisation parameters of the material
     * @param dropped Output: true if Geant4 gave parameters with x0 >= x1, replaced by no correction (see below)
     *
     * For a material that is not in the Sternheimer tables Geant4 computes the parameters with the Sternheimer and
     * Peierls (1971) recipe. For gases with C-bar >= 13.804 the recipe sets x1 = 5 and x0 = 0.326 C-bar - 2.5 (both
     * then moved for the density at STP), so x0 >= x1 when C-bar is above about 23, that is for air below about
     * 5e-9 g/cm3: in the SAND geometry only Vac (1.2e-11 g/cm3, C-bar 28.9; Vacuum_cryo, 1.15e-8 g/cm3, has C-bar
     * 22.07 and keeps its parameters). The intermediate region is then empty and the parameters are outside the range
     * of the recipe: Geant4 returns delta = 0 for X < x0 and 2 ln(10) X - C-bar above, while the ordering of the PDG
     * parametrisation (X >= x1 first) would give a negative delta between x1 and x0. The table stores no correction
     * (density_effect{}), which is what Geant4 gives for X < x0, that is beta gamma < 10^x0 (about 1e7 for Vac).
     * dE/dx there is negligible anyway.
     */
    density_effect sternheimer(const G4IonisParamMat& ion, bool& dropped) {
      density_effect d;
      d.a      = ion.GetAdensity();
      d.k      = ion.GetMdensity();
      d.x0     = ion.GetX0density();
      d.x1     = ion.GetX1density();
      d.c_bar  = ion.GetCdensity();
      d.delta0 = ion.GetD0density();
      dropped  = !(d.x0 < d.x1);
      return dropped ? density_effect{} : d;
    }

  } // namespace

  material_table::material_table(const ufw::config& cfg) {
    // No keys for now: the configuration is an empty object
    if (!cfg.is_object()) {
      UFW_ERROR("sand::material_table: the configuration must be an empty object {}, got {}.", "{}", cfg.dump());
    }
    for (auto const& item : cfg.items()) {
      UFW_ERROR("sand::material_table: unknown key '{}'; the configuration has no keys and must be an empty object {}, "
                "got {}.",
                item.key(), "{}", cfg.dump());
    }

    auto const materials  = ufw::context::current()->instance<root_tgeomanager>().materials();
    auto* nist            = G4NistManager::Instance();
    auto const* tabulated = G4IonisParamMat::GetDensityEffectData();
    double const g_cm3    = CLHEP::g / CLHEP::cm3; // Geant4 internal units of the edep-sim densities

    UFW_INFO("sand::material_table: {} materials in the geometry; I and density effect from Geant4 materials named "
             "'{}<name>', built from their composition.",
             materials.size(), s_geant4_prefix);

    m_entries.reserve(materials.size());
    for (auto const* m : materials) {
      std::string const name   = m->GetName();
      std::string const g4name = std::string(s_geant4_prefix) + name;
      if (m_index.count(name)) {
        UFW_ERROR("sand::material_table: material '{}' appears twice in the geometry.", name);
      }
      if (G4Material::GetMaterial(g4name, false)) {
        UFW_ERROR("sand::material_table: the Geant4 material '{}' already exists: the material table is built once per "
                  "process, as a global of the job.",
                  g4name);
      }

      // Composition and density from the geometry, checked before Geant4 sees them (its checks abort or only warn)
      auto const comps = components(*m);
      double sum       = 0.;
      for (auto const& c : comps) {
        if (!(c.fraction >= 0. && c.fraction <= 1.) || !(c.a > 0.)) {
          UFW_ERROR("sand::material_table: material '{}' has a component with Z = {}, A = {} g/mol and mass fraction "
                    "{}: expected A > 0 and a fraction in [0, 1].",
                    name, c.z, c.a, c.fraction);
        }
        sum += c.fraction;
      }
      // Same limit as the check of G4Material::AddElement()
      if (std::abs(sum - 1.) > CLHEP::perThousand) {
        UFW_ERROR("sand::material_table: the mass fractions of material '{}' sum to {}, not 1.", name, sum);
      }
      if (!(m->GetDensity() > 0.)) {
        UFW_ERROR("sand::material_table: material '{}' has density {} (Geant4 units): expected a positive value.", name,
                  m->GetDensity());
      }

      material_properties p;
      p.name             = name;
      p.density          = m->GetDensity() / g_cm3;
      p.radiation_length = m->GetRadLen();
      p.z_over_a         = z_over_a(comps);

      // Geant4 looks up tabulated density effect parameters and I by material name; the prefixed name is never
      // tabulated, the name of the GDML would have been in the simulation.
      if (tabulated && tabulated->GetIndex(name) >= 0) {
        UFW_WARN("sand::material_table: '{}' is the name of a material of the Geant4 density effect table: the "
                 "simulation used the tabulated I and density effect parameters, the table those of the composition.",
                 name);
      }

      // The Geant4 material from the composition, as the GDML reader builds it: elements with their mass fractions,
      // the density of the geometry (already in Geant4 internal units), the state of the geometry, and the
      // temperature and pressure that the reader gives a material without them.
      auto const elements = fractions_by_element(comps);
      auto* g4material = new G4Material(g4name, m->GetDensity(), static_cast<G4int>(elements.size()), geant4_state(*m),
                                        CLHEP::STP_Temperature, CLHEP::STP_Pressure);
      for (auto const& [z, w] : elements) {
        g4material->AddElement(nist->FindOrBuildElement(z), w);
      }
      // The G4Material belongs to the global material table of Geant4, which deletes it at the end of the process.

      auto const& ion   = *g4material->GetIonisation();
      bool dropped      = false;
      p.mean_excitation = ion.GetMeanExcitationEnergy() / CLHEP::MeV;
      p.sternheimer     = sternheimer(ion, dropped);
      UFW_INFO("sand::material_table: {}: density {:.6g} g/cm3, X0 {:.6g} mm, Z/A {:.6f} mol/g, I {:.4g} eV, "
               "C-bar {:.5g}.",
               name, p.density, p.radiation_length, p.z_over_a, p.mean_excitation / CLHEP::eV, p.sternheimer.c_bar);
      if (dropped) {
        UFW_INFO("sand::material_table: {}: Geant4 density effect parameters out of range (x0 = {:.5g} >= x1 = {:.5g}, "
                 "C-bar = {:.5g}): no density effect correction.",
                 name, ion.GetX0density(), ion.GetX1density(), ion.GetCdensity());
      }

      m_index.emplace(name, m_entries.size());
      m_entries.push_back(std::move(p));
    }
  }

  const material_properties& material_table::at(const std::string& name) const {
    auto const* p = find(name);
    if (!p) {
      UFW_EXCEPT(unknown_material, name);
    }
    return *p;
  }

  const material_properties* material_table::find(const std::string& name) const {
    auto const it = m_index.find(name);
    return it == m_index.end() ? nullptr : &m_entries[it->second];
  }

  std::vector<std::string> material_table::names() const {
    std::vector<std::string> out;
    out.reserve(m_entries.size());
    for (auto const& e : m_entries) {
      out.push_back(e.name);
    }
    return out;
  }

} // namespace sand
