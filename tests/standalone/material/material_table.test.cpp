#define BOOST_TEST_MODULE material_table
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <material/material_properties.hpp>
#include <material/material_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <G4DensityEffectData.hh>
#include <G4Element.hh>
#include <G4IonisParamElm.hh>
#include <G4IonisParamMat.hh>
#include <G4Material.hh>
#include <G4NistManager.hh>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <TGeoManager.h>
#include <TGeoMaterial.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

// sand::material_table with the geometry of the sandreco data in the image (the file of the geoinfo tests): every
// material of the geometry, the quantities from the geometry against a reference computation written in this test
// (the conversions of the geometric description of the tracker stations), and I and the Sternheimer parameters
// against those of a Geant4 material built
// as the GDML reader of Geant4 builds it in the simulation, from the isotopes of the geometry.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// Number of materials of that geometry (33; the 2026.03.06 geometry of the validation samples has 30)
  std::size_t constexpr n_materials = 33;

  /**
   * Relative tolerance between the densities of the file in g/cm3 and their nominal values. The edep-sim files store
   * densities in the internal units of the Geant4 that wrote them, where 1 g/cm3 is 1 / e_SI with the SI 2019 electron
   * charge; the CLHEP of Geant4 10.6.3 has the CODATA 2006 value, 9.2e-8 relative off (see the README). Checked below
   * to cover that difference.
   */
  double constexpr s_density_unit_tolerance = 1e-7;

  /// Exact SI 2019 electron charge [C], which defines the density unit of the files (see above)
  double constexpr e_si_2019 = 1.602176634e-19;

  /**
   * Relative tolerance between two Geant4 computations of the same formula on the same composition at different
   * densities (the Bragg rule of I, through the numbers of atoms per volume): a few roundings of order 1e-16 each.
   */
  double constexpr s_rounding = 1e-12;

  /// The job context, with the geometry and the table as globals: one of each for the whole test program.
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(
          ufw::json{{"globals",
                     {{"sand::root_tgeomanager", {{"geometry", edep}}}, {"sand::material_table", ufw::json::object()}}},
                    {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  /// The table of the job, built once.
  const sand::material_table& job_table() {
    context();
    return ufw::context::current()->instance<sand::material_table>();
  }

  /// The ROOT material of the geometry.
  const TGeoMaterial& geo_material(const std::string& name) {
    context();
    auto const* m = gGeoManager->GetMaterial(name.c_str());
    BOOST_REQUIRE_MESSAGE(m, "no material " << name << " in the geometry");
    return *m;
  }

  /// The Geant4 material built by the table.
  const G4Material& g4_material(const std::string& name) {
    auto const* m = G4Material::GetMaterial(std::string(sand::material_table::s_geant4_prefix) + name, false);
    BOOST_REQUIRE_MESSAGE(m, "no Geant4 material for " << name);
    return *m;
  }

  // --------------------------------------------------------------------------------------------------------------
  // Reference computation of density, X0 and Z/A from a TGeoMaterial, written here independently of material_table:
  // density from the Geant4 internal units with CLHEP::g / CLHEP::cm3, Z/A as sum_i w_i Z_i / A_i over the components
  // of the TGeoMaterial (isotopes as separate components), X0 from GetRadLen(). The same conversions are used by the
  // geometric description of the tracker stations (geoinfo::tracker_info). The "_155" suffix of the names marks this
  // reference computation.

  struct element_fraction {
    int z;
    double a;
    double fraction;
  };

  std::vector<element_fraction> elements_155(const TGeoMaterial& material) {
    std::vector<element_fraction> ret;
    if (material.IsMixture()) {
      const auto& mix = static_cast<const TGeoMixture&>(material);
      for (int i = 0; i != mix.GetNelements(); ++i) {
        ret.push_back({int(std::lround(mix.GetZmixt()[i])), mix.GetAmixt()[i], mix.GetWmixt()[i]});
      }
    } else {
      ret.push_back({int(std::lround(material.GetZ())), material.GetA(), 1.0});
    }
    return ret;
  }

  double z_over_a_155(const std::vector<element_fraction>& elements) {
    double sum = 0.0;
    for (const auto& e : elements) {
      sum += e.fraction * e.z / e.a;
    }
    return sum;
  }

  double density_155(const TGeoMaterial& material) { return material.GetDensity() / (CLHEP::g / CLHEP::cm3); }

  /// Mass fractions of a geometry material by element (isotopes summed)
  std::map<int, double> fractions(const TGeoMaterial& m) {
    std::map<int, double> f;
    for (auto const& e : elements_155(m)) {
      f[e.z] += e.fraction;
    }
    return f;
  }

  /**
   * A Geant4 material built as the GDML reader of Geant4 (G4GDMLReadMaterials::MaterialRead()) builds the material of
   * the simulation: under the name of the geometry, without prefix; the isotopes of the geometry as G4Isotopes, grouped
   * by Z into G4Elements with their abundances (atom fractions, from the mass fractions divided by the isotope masses);
   * the elements with their mass fractions; the density of the geometry; no state (Geant4 chooses it from the density)
   * and the default temperature and pressure of the reader. The name is that of the GDML, so the test also checks
   * that the prefix of the table changes nothing.
   */
  const G4Material& as_gdml(const TGeoMaterial& m) {
    std::string const name = m.GetName();
    if (auto const* done = G4Material::GetMaterial(name, false)) {
      return *done;
    }
    std::map<int, std::vector<element_fraction>> by_z;
    for (auto const& e : elements_155(m)) {
      by_z[e.z].push_back(e);
    }
    auto* g4 = new G4Material(name, m.GetDensity(), static_cast<G4int>(by_z.size()), kStateUndefined,
                              CLHEP::STP_Temperature, CLHEP::STP_Pressure);
    for (auto const& [z, isotopes] : by_z) {
      std::string const el_name = name + "_Z" + std::to_string(z);
      auto* el                  = new G4Element(el_name, el_name, static_cast<G4int>(isotopes.size()));
      double mass = 0., atoms = 0.;
      for (auto const& i : isotopes) {
        mass += i.fraction;
        atoms += i.fraction / i.a;
      }
      for (std::size_t k = 0; k != isotopes.size(); ++k) {
        auto const& i = isotopes[k];
        auto* iso     = new G4Isotope(el_name + "_" + std::to_string(k), z, static_cast<G4int>(std::lround(i.a)),
                                      i.a * CLHEP::g / CLHEP::mole);
        el->AddIsotope(iso, i.fraction / i.a / atoms);
      }
      g4->AddElement(el, mass);
    }
    return *g4;
  }

  /**
   * The material of as_gdml() with each element replaced by an element of the same Z and the mass of the NIST
   * element, under the name of the geometry with a suffix: the construction of the GDML reader with the elements of
   * the table.
   */
  const G4Material& as_gdml_nist_masses(const TGeoMaterial& m) {
    std::string const name = std::string(m.GetName()) + "_nist_masses";
    if (auto const* done = G4Material::GetMaterial(name, false)) {
      return *done;
    }
    auto const f = fractions(m);
    auto* g4     = new G4Material(name, m.GetDensity(), static_cast<G4int>(f.size()), kStateUndefined,
                                  CLHEP::STP_Temperature, CLHEP::STP_Pressure);
    for (auto const& [z, w] : f) {
      std::string const el_name = name + "_Z" + std::to_string(z);
      g4->AddElement(new G4Element(el_name, el_name, z, G4NistManager::Instance()->FindOrBuildElement(z)->GetA()), w);
    }
    return *g4;
  }

  /// Largest |ln(A / A_NIST)| over the elements of a Geant4 material
  double largest_mass_difference(const G4Material& m) {
    double d = 0.;
    for (std::size_t i = 0; i != m.GetNumberOfElements(); ++i) {
      auto const* el = m.GetElement(static_cast<G4int>(i));
      d              = std::max(
          d, std::abs(std::log(el->GetA() / G4NistManager::Instance()->FindOrBuildElement(el->GetZasInt())->GetA())));
    }
    return d;
  }

  /// Largest |ln(I_element / I)| over the elements of a Geant4 material, I that of the material
  double largest_log_i_spread(const G4Material& m, double i) {
    double s = 0.;
    for (std::size_t k = 0; k != m.GetNumberOfElements(); ++k) {
      s = std::max(
          s, std::abs(std::log(m.GetElement(static_cast<G4int>(k))->GetIonisation()->GetMeanExcitationEnergy() / i)));
    }
    return s;
  }

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }
} // namespace

BOOST_AUTO_TEST_SUITE(configuration)

// The configuration is an empty object: a key, or a value that is not an object, is rejected before anything is
// built, with the key in the message.
BOOST_AUTO_TEST_CASE(unknown_key_rejected) {
  try {
    sand::material_table t(ufw::config(ufw::json{{"geometry", "x.root"}}));
    BOOST_ERROR("no error for an unknown key");
  } catch (const ufw::exception& e) {
    BOOST_CHECK(contains(e.what(), "unknown key 'geometry'"));
  }
  BOOST_CHECK_THROW(sand::material_table(ufw::config(ufw::json::array({1, 2}))), ufw::exception);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(table)

// Every material of the geometry is in the table, under its name and in the same order: those of
// sand::root_tgeomanager::materials(), the list the table is built from, which are those of the TGeoManager.
BOOST_AUTO_TEST_CASE(all_materials) {
  auto const& t        = job_table();
  auto const materials = ufw::context::current()->instance<sand::root_tgeomanager>().materials();
  BOOST_CHECK_EQUAL(t.size(), materials.size());
  BOOST_CHECK_EQUAL(t.size(), static_cast<std::size_t>(gGeoManager->GetListOfMaterials()->GetSize()));
  BOOST_CHECK_EQUAL(t.size(), n_materials);
  auto const names = t.names();
  BOOST_REQUIRE_EQUAL(names.size(), t.size());
  for (std::size_t k = 0; k != materials.size(); ++k) {
    BOOST_CHECK_EQUAL(names[k], materials[k]->GetName());
  }
  std::size_t i = 0;
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
    BOOST_CHECK_EQUAL(names[i++], m->GetName());
    auto const* p = t.find(m->GetName());
    BOOST_REQUIRE(p);
    BOOST_CHECK_EQUAL(p, &t.at(m->GetName()));
    BOOST_CHECK_EQUAL(p->name, m->GetName());
  }
  // The materials of the brief present in this geometry (all those of the 2026.03.06 geometry but SteelTMS)
  for (auto const* n : {"Air",          "Air35C",      "Aluminum",  "C3H6",
                        "Carbon_fiber", "Copper",      "EJ280WLS",  "FR4",
                        "G10",          "GAr",         "Gold",      "Graphite",
                        "Iron",         "LAr",         "Lead",      "LowDensityCarbonSteel",
                        "Mylar",        "NitrogenGas", "PSA",       "PVT",
                        "Polyurethane", "Rock",        "SSteel304", "Scintillator",
                        "Silicon",      "Steel",       "Vac",       "Vacuum_cryo",
                        "driftGas"}) {
    BOOST_CHECK_MESSAGE(t.find(n), "missing " << n);
  }
}

// Density, X0 and Z/A are those of the geometry, equal bit for bit to the reference computation above, for every
// material.
BOOST_AUTO_TEST_CASE(geometry_quantities_as_155) {
  auto const& t = job_table();
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
    auto const& p = t.at(m->GetName());
    BOOST_CHECK_EQUAL(p.density, density_155(*m));
    BOOST_CHECK_EQUAL(p.radiation_length, m->GetRadLen());
    BOOST_CHECK_EQUAL(p.z_over_a, z_over_a_155(elements_155(*m)));
  }
  // The density unit of the files: Graphite is 2.23 g/cm3 in the GDML
  BOOST_CHECK_LT(std::abs(CLHEP::e_SI / e_si_2019 - 1.), s_density_unit_tolerance);
  BOOST_CHECK_CLOSE_FRACTION(t.at("Graphite").density, 2.23, s_density_unit_tolerance);
}

// I and the Sternheimer parameters are those of the Geant4 material built by the table, for every material, except
// that parameters with x0 >= x1 are replaced by no correction: only Vac (1.2e-11 g/cm3) in this geometry, see
// material_table.cpp. The Geant4 materials have the prefixed name, the density and the state of the geometry, the
// temperature and pressure of the GDML reader (STP), and the NIST elements with the mass fractions of the geometry.
BOOST_AUTO_TEST_CASE(ionisation_from_geant4) {
  auto const& t = job_table();
  int dropped   = 0;
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
    std::string const name = m->GetName();
    auto const& p          = t.at(name);
    auto const& g4         = g4_material(name);
    auto const& ion        = *g4.GetIonisation();
    BOOST_CHECK_EQUAL(g4.GetDensity(), m->GetDensity());
    BOOST_CHECK_EQUAL(g4.GetTemperature(), CLHEP::STP_Temperature);
    BOOST_CHECK_EQUAL(g4.GetPressure(), CLHEP::STP_Pressure);
    BOOST_CHECK_EQUAL(g4.GetState(), m->GetState() == TGeoMaterial::kMatStateGas ? kStateGas : kStateSolid);
    auto const f = fractions(*m);
    BOOST_REQUIRE_EQUAL(g4.GetNumberOfElements(), f.size());
    for (std::size_t k = 0; k != g4.GetNumberOfElements(); ++k) {
      auto const* el = g4.GetElement(static_cast<G4int>(k));
      BOOST_CHECK_EQUAL(el, G4NistManager::Instance()->FindOrBuildElement(el->GetZasInt()));
      BOOST_CHECK_EQUAL(g4.GetFractionVector()[k], f.at(el->GetZasInt()));
    }
    BOOST_CHECK_EQUAL(p.mean_excitation, ion.GetMeanExcitationEnergy());
    BOOST_CHECK_GT(p.mean_excitation, 0.);
    if (ion.GetX0density() < ion.GetX1density()) {
      BOOST_CHECK(p.sternheimer.enabled());
      BOOST_CHECK_EQUAL(p.sternheimer.a, ion.GetAdensity());
      BOOST_CHECK_EQUAL(p.sternheimer.k, ion.GetMdensity());
      BOOST_CHECK_EQUAL(p.sternheimer.x0, ion.GetX0density());
      BOOST_CHECK_EQUAL(p.sternheimer.x1, ion.GetX1density());
      BOOST_CHECK_EQUAL(p.sternheimer.c_bar, ion.GetCdensity());
      BOOST_CHECK_EQUAL(p.sternheimer.delta0, ion.GetD0density());
    } else {
      ++dropped;
      BOOST_CHECK_MESSAGE(!p.sternheimer.enabled(), name << ": density effect not dropped");
      BOOST_CHECK_EQUAL(name, "Vac");
    }
  }
  BOOST_CHECK_EQUAL(dropped, 1);
}

// The names: Geant4 looks up tabulated I and density effect parameters by material name (G4DensityEffectData, in
// G4IonisParamMat::ComputeDensityEffectParameters() and FindMeanExcitationEnergy()), and I also by chemical formula.
// No name of the geometry, with or without the prefix of the table, is tabulated, and the materials have no formula
// (the GDML reader never sets one): the table and the simulation take the same path.
BOOST_AUTO_TEST_CASE(names_not_tabulated) {
  auto const& t     = job_table();
  auto const* table = G4IonisParamMat::GetDensityEffectData();
  BOOST_REQUIRE(table);
  for (auto const& name : t.names()) {
    BOOST_CHECK_MESSAGE(table->GetIndex(name) < 0, name << " is tabulated");
    BOOST_CHECK_MESSAGE(table->GetIndex(std::string(sand::material_table::s_geant4_prefix) + name) < 0,
                        name << " is tabulated with the prefix");
    BOOST_CHECK(g4_material(name).GetChemicalFormula().empty());
  }
}

BOOST_AUTO_TEST_CASE(same_as_simulation) {
  auto const& t         = job_table();
  double const two_ln10 = 2. * std::log(10.);
  double worst_i = 0., worst_c = 0., worst_x = 0., worst_a = 0.;
  std::string worst_name;
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
    std::string const name = m->GetName();
    BOOST_TEST_CONTEXT(name) {
      auto const& p   = t.at(name);
      auto const& sim = as_gdml(*m);
      auto const& ion = *sim.GetIonisation();
      BOOST_CHECK_EQUAL(sim.GetState(), g4_material(name).GetState());

      // The same construction with the masses of the NIST elements gives the table exactly
      auto const& same = *as_gdml_nist_masses(*m).GetIonisation();
      BOOST_CHECK_EQUAL(p.mean_excitation, same.GetMeanExcitationEnergy());
      if (p.sternheimer.enabled()) {
        BOOST_CHECK_EQUAL(p.sternheimer.a, same.GetAdensity());
        BOOST_CHECK_EQUAL(p.sternheimer.k, same.GetMdensity());
        BOOST_CHECK_EQUAL(p.sternheimer.x0, same.GetX0density());
        BOOST_CHECK_EQUAL(p.sternheimer.x1, same.GetX1density());
        BOOST_CHECK_EQUAL(p.sternheimer.c_bar, same.GetCdensity());
        BOOST_CHECK_EQUAL(p.sternheimer.delta0, same.GetD0density());
      }

      // With the isotopes of the geometry: within the bounds that follow from the element masses
      double const delta = largest_mass_difference(sim);
      double const tol_i = delta * largest_log_i_spread(sim, p.mean_excitation) + delta * delta;
      double const tol_c = 2. * tol_i + delta;
      double const tol_x = tol_c;
      double const d_i   = std::abs(std::log(p.mean_excitation / ion.GetMeanExcitationEnergy()));
      BOOST_CHECK_LE(d_i, tol_i);
      worst_i = std::max(worst_i, d_i);
      if (!p.sternheimer.enabled()) {
        // Vac: the parameters of the simulation are out of range as well, no correction below beta gamma = 10^x0
        BOOST_CHECK_GE(ion.GetX0density(), ion.GetX1density());
        continue;
      }
      auto const& d      = p.sternheimer;
      double const gap   = d.x1 - d.x0;
      double const tol_a = (tol_c + two_ln10 * tol_x) / std::pow(gap, d.k) + std::abs(d.a) * d.k * 2. * tol_x / gap;
      BOOST_CHECK_EQUAL(d.k, ion.GetMdensity());
      BOOST_CHECK_EQUAL(d.delta0, ion.GetD0density());
      BOOST_CHECK_LE(std::abs(d.c_bar - ion.GetCdensity()), tol_c);
      BOOST_CHECK_LE(std::abs(d.x0 - ion.GetX0density()), tol_x);
      BOOST_CHECK_LE(std::abs(d.x1 - ion.GetX1density()), tol_x);
      BOOST_CHECK_LE(std::abs(d.a - ion.GetAdensity()), tol_a);
      if (std::abs(d.c_bar - ion.GetCdensity()) > worst_c) {
        worst_c    = std::abs(d.c_bar - ion.GetCdensity());
        worst_name = name;
      }
      worst_x = std::max({worst_x, std::abs(d.x0 - ion.GetX0density()), std::abs(d.x1 - ion.GetX1density())});
      worst_a = std::max(worst_a, std::abs(d.a - ion.GetAdensity()) / std::abs(d.a));
      BOOST_TEST_MESSAGE(name << ": largest |ln(A/A_NIST)| " << delta << ", |ln(I/I_sim)| " << d_i << " (tolerance "
                              << tol_i << "), |dC| " << std::abs(d.c_bar - ion.GetCdensity()) << " (" << tol_c
                              << "), ln(n_e/n_e,sim) "
                              << std::log(g4_material(name).GetElectronDensity() / sim.GetElectronDensity()));
    }
  }
  BOOST_TEST_MESSAGE("largest differences from the simulation: |ln(I/I_sim)| "
                     << worst_i << ", |dC| " << worst_c << " (" << worst_name << "), |dx| " << worst_x << ", |da/a| "
                     << worst_a);
}

// The vacua, made of air at low density. Vac (1.2e-11 g/cm3) has no density effect, since the Geant4 parameters are
// out of range (x0 >= x1); Vacuum_cryo (1.15e-8 g/cm3) is above the limit and keeps them. I does not depend on the
// density: both have the I of Air, whose composition is the same.
BOOST_AUTO_TEST_CASE(vacua) {
  auto const& t = job_table();
  BOOST_CHECK(fractions(geo_material("Vac")) == fractions(geo_material("Air")));
  BOOST_CHECK(fractions(geo_material("Vacuum_cryo")) == fractions(geo_material("Air")));
  BOOST_CHECK_CLOSE_FRACTION(t.at("Vac").mean_excitation, t.at("Air").mean_excitation, s_rounding);
  BOOST_CHECK_CLOSE_FRACTION(t.at("Vacuum_cryo").mean_excitation, t.at("Air").mean_excitation, s_rounding);
  BOOST_CHECK(!t.at("Vac").sternheimer.enabled());
  auto const& vac = *g4_material("Vac").GetIonisation();
  BOOST_CHECK_GE(vac.GetX0density(), vac.GetX1density());
  auto const& cryo = t.at("Vacuum_cryo").sternheimer;
  BOOST_CHECK(cryo.enabled());
  BOOST_CHECK_LT(cryo.x0, cryo.x1);
  BOOST_TEST_MESSAGE("Vac: Geant4 C " << vac.GetCdensity() << ", x0 " << vac.GetX0density() << ", x1 "
                                      << vac.GetX1density() << "; Vacuum_cryo: C " << cryo.c_bar << ", x0 " << cryo.x0
                                      << ", x1 " << cryo.x1);
}

// A name not in the table: at() throws with the name, find() returns nullptr.
BOOST_AUTO_TEST_CASE(unknown_name) {
  auto const& t = job_table();
  BOOST_CHECK(t.find("Unobtainium") == nullptr);
  BOOST_CHECK_THROW((void)t.at("Unobtainium"), sand::material_table::unknown_material);
  try {
    (void)t.at("Unobtainium");
  } catch (const ufw::exception& e) {
    BOOST_CHECK(contains(e.what(), "'Unobtainium'"));
  }
}

// The Geant4 materials are global to the process: a second table cannot be built.
BOOST_AUTO_TEST_CASE(built_once) {
  job_table();
  try {
    sand::material_table again(ufw::config(ufw::json::object()));
    BOOST_ERROR("a second table was built");
  } catch (const ufw::exception& e) {
    BOOST_CHECK(contains(e.what(), "already exists"));
  }
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
