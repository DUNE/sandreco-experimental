/**
 * @file
 * @brief Implementation of @ref sand::material_table, the properties of the materials of the geometry, with the mean
 *        excitation energy and the Sternheimer parameters from Geant4.
 */

#include <material/material_table.hpp>

#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/context.hpp>

#include <G4IonisParamMat.hh>
#include <G4Material.hh>
#include <G4NistManager.hh>

#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>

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

    /// Mass fractions by element of a Geant4 material.
    std::map<int, double> fractions_by_element(const G4Material& m) {
      std::map<int, double> out;
      for (std::size_t i = 0; i != m.GetNumberOfElements(); ++i) {
        out[m.GetElement(static_cast<G4int>(i))->GetZasInt()] += m.GetFractionVector()[i];
      }
      return out;
    }

    /// "Z:w Z:w ..." for the log.
    std::string format_fractions(const std::map<int, double>& f) {
      std::string out;
      for (auto const& [z, w] : f) {
        out += fmt::format("{}{}:{:.6f}", out.empty() ? "" : " ", z, w);
      }
      return out;
    }

    /// Whether two compositions have the same elements and mass fractions within
    /// material_table::s_composition_tolerance.
    bool same_composition(const std::map<int, double>& a, const std::map<int, double>& b) {
      if (a.size() != b.size()) {
        return false;
      }
      for (auto ia = a.begin(), ib = b.begin(); ia != a.end(); ++ia, ++ib) {
        if (ia->first != ib->first || std::abs(ia->second - ib->second) > material_table::s_composition_tolerance) {
          return false;
        }
      }
      return true;
    }

    /// Geant4 state of a ROOT material, so that Geant4 picks the same density effect parametrisation (condensed or
    /// gas) as for the material of the simulation. Undefined lets Geant4 choose from the density, as it does for a
    /// GDML material without state.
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
     * Peierls (1971) recipe. For gases with C-bar >= 13.804 the recipe sets x1 = 5 and x0 = 0.326 C-bar - 2.5, so
     * x0 >= x1 when C-bar is above about 23, that is for air below about 5e-9 g/cm3: in the SAND geometry only Vac
     * (1.2e-11 g/cm3, C-bar 29.0; Vacuum_cryo, 1.15e-8 g/cm3, has C-bar 22.1 and keeps its parameters). The
     * intermediate region is then empty and the parameters are outside the range of the recipe: Geant4 returns
     * delta = 0 for X < x0 and 2 ln(10) X - C-bar above, while the ordering of the PDG parametrisation (X >= x1 first)
     * would give a negative delta between x1 and x0. The table stores no correction (density_effect{}), which is what
     * Geant4 gives for X < x0, that is beta gamma < 10^x0 (about 1e7 for Vac). dE/dx there is negligible anyway.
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

  const std::vector<material_table::nist_equivalent>& material_table::nist_equivalents() {
    // The only table of the component, of names only. A material is listed here when Geant4 has a NIST material of
    // the same substance; the composition is checked at construction.
    static const std::vector<nist_equivalent> table{
        {"Graphite", "G4_GRAPHITE"},
        {"C3H6", "G4_POLYPROPYLENE"},
        {"Mylar", "G4_MYLAR"},
        {"Aluminum", "G4_Al"},
        {"Copper", "G4_Cu"},
        {"Gold", "G4_Au"},
        {"Iron", "G4_Fe"},
        {"Lead", "G4_Pb"},
        {"Silicon", "G4_Si"},
        {"LAr", "G4_lAr"},
        {"GAr", "G4_Ar"},
        {"Air", "G4_AIR"},
        {"NitrogenGas", "G4_N"},
        {"Scintillator", "G4_PLASTIC_SC_VINYLTOLUENE"},
        {"PVT", "G4_PLASTIC_SC_VINYLTOLUENE"},
    };
    return table;
  }

  std::string_view material_table::to_string(ionisation_origin o) {
    return o == ionisation_origin::nist_base ? "nist_base" : "composition";
  }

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

    // The TGeoManager of the job, reached through a volume of the navigator: root_tgeomanager gives navigators only
    auto& tgm              = ufw::context::current()->instance<root_tgeomanager>();
    auto const* node       = tgm.navigator()->GetCurrentNode();
    TGeoManager const* geo = node ? node->GetVolume()->GetGeoManager() : nullptr;
    if (!geo) {
      UFW_ERROR("sand::material_table: no geometry: the navigator of sand::root_tgeomanager has no current volume.");
    }
    auto* nist         = G4NistManager::Instance();
    double const g_cm3 = CLHEP::g / CLHEP::cm3; // Geant4 internal units of the edep-sim densities

    UFW_INFO("sand::material_table: {} materials in the geometry; I and density effect from Geant4 materials named "
             "'{}<name>'.",
             geo->GetListOfMaterials()->GetSize(), s_geant4_prefix);

    TIter next(geo->GetListOfMaterials());
    while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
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

      entry e;
      e.properties.name             = name;
      e.properties.density          = m->GetDensity() / g_cm3;
      e.properties.radiation_length = m->GetRadLen();
      e.properties.z_over_a         = z_over_a(comps);

      // The Geant4 material: from the NIST equivalent if the composition is the same, otherwise from the elements.
      // The density of the TGeoMaterial is already in Geant4 internal units, so it is passed as it is.
      auto const elements    = fractions_by_element(comps);
      G4Material* g4material = nullptr;
      std::string nist_name;
      for (auto const& eq : nist_equivalents()) {
        if (eq.geometry == name) {
          nist_name = eq.nist;
        }
      }
      if (!nist_name.empty()) {
        auto const* base = nist->FindOrBuildMaterial(nist_name);
        if (!base) {
          UFW_ERROR("sand::material_table: Geant4 has no NIST material '{}', the equivalent of '{}'.", nist_name, name);
        }
        auto const nist_f = fractions_by_element(*base);
        if (same_composition(elements, nist_f)) {
          g4material = nist->BuildMaterialWithNewDensity(g4name, nist_name, m->GetDensity());
          e.origin   = ionisation_origin::nist_base;
        } else {
          UFW_WARN("sand::material_table: '{}' differs from its NIST equivalent '{}' (elements Z:w {} in the geometry, "
                   "{} in Geant4; tolerance {} on each fraction): I and density effect from its composition.",
                   name, nist_name, format_fractions(elements), format_fractions(nist_f), s_composition_tolerance);
        }
      }
      if (!g4material) {
        g4material = new G4Material(g4name, m->GetDensity(), static_cast<G4int>(elements.size()), geant4_state(*m));
        for (auto const& [z, w] : elements) {
          g4material->AddElement(nist->FindOrBuildElement(z), w);
        }
        e.origin = ionisation_origin::composition;
      }
      // The G4Material belongs to the global material table of Geant4, which deletes it at the end of the process.

      auto const& ion              = *g4material->GetIonisation();
      bool dropped                 = false;
      e.properties.mean_excitation = ion.GetMeanExcitationEnergy() / CLHEP::MeV;
      e.properties.sternheimer     = sternheimer(ion, dropped);
      auto const& p                = e.properties;
      UFW_INFO("sand::material_table: {}: density {:.6g} g/cm3, X0 {:.6g} mm, Z/A {:.6f} mol/g, I {:.4g} eV, "
               "C-bar {:.5g}, origin {}{}.",
               name, p.density, p.radiation_length, p.z_over_a, p.mean_excitation / CLHEP::eV, p.sternheimer.c_bar,
               to_string(e.origin), e.origin == ionisation_origin::nist_base ? " (" + nist_name + ")" : "");
      if (dropped) {
        UFW_INFO("sand::material_table: {}: Geant4 density effect parameters out of range (x0 = {:.5g} >= x1 = {:.5g}, "
                 "C-bar = {:.5g}): no density effect correction.",
                 name, ion.GetX0density(), ion.GetX1density(), ion.GetCdensity());
      }

      m_index.emplace(name, m_entries.size());
      m_entries.push_back(std::move(e));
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
    return it == m_index.end() ? nullptr : &m_entries[it->second].properties;
  }

  material_table::ionisation_origin material_table::origin(const std::string& name) const {
    auto const it = m_index.find(name);
    if (it == m_index.end()) {
      UFW_EXCEPT(unknown_material, name);
    }
    return m_entries[it->second].origin;
  }

  std::vector<std::string> material_table::names() const {
    std::vector<std::string> out;
    out.reserve(m_entries.size());
    for (auto const& e : m_entries) {
      out.push_back(e.properties.name);
    }
    return out;
  }

} // namespace sand
