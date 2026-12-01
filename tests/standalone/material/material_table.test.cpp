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
// material of the TGeoManager, the quantities from the geometry against the computation of the tracker material
// description of geoinfo (branch 155), and I and the Sternheimer parameters against Geant4 and against the table of
// that branch for Graphite, C3H6 and Mylar.
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using origin = sand::material_table::ionisation_origin;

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
   * Tolerance of the comparisons with the Geant4 rules recomputed in the test: absolute on the dimensionless
   * Sternheimer parameters (order 0.01 to 30), relative on I. Geant4 applies its corrections with G4Log and G4Exp,
   * fast approximations accurate to a few units in the last place, where the test uses std::log and std::exp, and in
   * a different order: a few operations on numbers of order 10 differ by about 1e-15.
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
  // The computation of the tracker material description of geoinfo (branch 155, tracker_material.cpp), written again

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

  /// I and Sternheimer parameters of the table of branch 155 (I in eV)
  struct table_155 {
    double i_ev, a, k, x0, x1, c, delta0;
  };

  /// The entries of branch 155: Graphite, C3H6, Mylar (tracker_material.cpp, s_material_constants)
  std::map<std::string, table_155> const values_155{
      {"Graphite", {78.0, 0.26142, 2.8697, -0.0178, 2.3415, 2.8680, 0.12}},
      {"C3H6", {56.5, 0.15045, 3.2855, 0.1534, 2.4822, 3.1252, 0.0}},
      {"Mylar", {78.7, 0.12679, 3.3076, 0.1562, 2.6507, 3.3262, 0.0}},
  };

  // --------------------------------------------------------------------------------------------------------------
  // Geant4 10.6.3 rules (G4IonisParamMat::ComputeDensityEffectParameters, SetMeanExcitationEnergy), written again

  /// An entry of G4DensityEffectData (the Sternheimer, Berger and Seltzer 1984 table)
  struct g4_entry {
    double c, x0, x1, a, m, d0;
  };

  g4_entry entry(int idx) {
    auto const* d = G4IonisParamMat::GetDensityEffectData();
    BOOST_REQUIRE(d && idx >= 0);
    return {d->GetCdensity(idx), d->GetX0density(idx), d->GetX1density(idx),
            d->GetAdensity(idx), d->GetMdensity(idx),  d->GetDelta0density(idx)};
  }

  /**
   * Parameters of a table entry moved by Geant4: by corr = ln(rho_ref / rho) for the density and by
   * 2 ln(I / I0) for a mean excitation energy I set after construction (I0 that of the construction); C-bar moves by
   * the sum, x0 and x1 by the sum / (2 ln 10). For insulators (delta0 = 0) a is recomputed from the moved C-bar, x0, x1
   * before the I correction, which gives a = (C - 2 ln10 x0) / (x1 - x0)^m with the values of the entry.
   */
  sand::density_effect moved(const g4_entry& e, double corr, double i_shift) {
    double const two_ln10 = 2. * std::log(10.);
    sand::density_effect d;
    d.c_bar  = e.c + corr + i_shift;
    d.x0     = e.x0 + (corr + i_shift) / two_ln10;
    d.x1     = e.x1 + (corr + i_shift) / two_ln10;
    d.a      = e.d0 == 0. ? (e.c - two_ln10 * e.x0) / std::pow(e.x1 - e.x0, e.m) : e.a;
    d.k      = e.m;
    d.delta0 = e.d0;
    return d;
  }

  /// Mean excitation energy of a NIST element [MeV]
  double element_i(int z) {
    return G4NistManager::Instance()->FindOrBuildElement(z)->GetIonisation()->GetMeanExcitationEnergy();
  }

  /// Bragg rule of Geant4: ln I = sum_i n_i Z_i ln I_i / sum_i n_i Z_i, n_i atoms per volume (w_i / A_i) [MeV]
  double bragg_i(const std::map<int, double>& fractions) {
    double num = 0., den = 0.;
    for (auto const& [z, w] : fractions) {
      auto const* el  = G4NistManager::Instance()->FindOrBuildElement(z);
      double const nz = w / el->GetA() * el->GetZ();
      num += nz * std::log(element_i(z));
      den += nz;
    }
    return std::exp(num / den);
  }

  /// Bragg rule of Geant4 for the composition of a Geant4 material [MeV]
  double bragg_i(const G4Material& m) {
    std::map<int, double> f;
    for (std::size_t i = 0; i != m.GetNumberOfElements(); ++i) {
      f[m.GetElement(static_cast<int>(i))->GetZasInt()] += m.GetFractionVector()[i];
    }
    return bragg_i(f);
  }

  /// Mass fractions of a geometry material by element (isotopes summed)
  std::map<int, double> fractions(const TGeoMaterial& m) {
    std::map<int, double> f;
    for (auto const& e : elements_155(m)) {
      f[e.z] += e.fraction;
    }
    return f;
  }

  void check_close(const sand::density_effect& got, const sand::density_effect& want) {
    BOOST_CHECK_SMALL(got.a - want.a, s_rounding);
    BOOST_CHECK_SMALL(got.k - want.k, s_rounding);
    BOOST_CHECK_SMALL(got.x0 - want.x0, s_rounding);
    BOOST_CHECK_SMALL(got.x1 - want.x1, s_rounding);
    BOOST_CHECK_SMALL(got.c_bar - want.c_bar, s_rounding);
    BOOST_CHECK_SMALL(got.delta0 - want.delta0, s_rounding);
  }

  /// Log the parameters of the table and those of branch 155 side by side.
  void print_vs_155(const std::string& name, const sand::material_properties& p) {
    auto const& t = values_155.at(name);
    auto const& d = p.sternheimer;
    BOOST_TEST_MESSAGE(name << ": I " << p.mean_excitation / CLHEP::eV << " eV (155: " << t.i_ev << "); a " << d.a
                            << " (" << t.a << "), k " << d.k << " (" << t.k << "), x0 " << d.x0 << " (" << t.x0
                            << "), x1 " << d.x1 << " (" << t.x1 << "), C " << d.c_bar << " (" << t.c << "), delta0 "
                            << d.delta0 << " (" << t.delta0 << ")");
  }

  /// The table of branch 155 is the Geant4 entry of the NIST material, unchanged, with the I of the NIST material.
  void check_155_is_entry(const std::string& name, const std::string& nist) {
    auto const& t = values_155.at(name);
    auto const e  = entry(G4IonisParamMat::GetDensityEffectData()->GetIndex(nist));
    BOOST_CHECK_EQUAL(t.a, e.a);
    BOOST_CHECK_EQUAL(t.k, e.m);
    BOOST_CHECK_EQUAL(t.x0, e.x0);
    BOOST_CHECK_EQUAL(t.x1, e.x1);
    BOOST_CHECK_EQUAL(t.c, e.c);
    BOOST_CHECK_EQUAL(t.delta0, e.d0);
    auto const* base = G4NistManager::Instance()->FindOrBuildMaterial(nist);
    BOOST_REQUIRE(base);
    BOOST_CHECK_EQUAL(t.i_ev * CLHEP::eV, base->GetIonisation()->GetMeanExcitationEnergy());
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

// Every material of the TGeoManager is in the table, under its name and in the same order.
BOOST_AUTO_TEST_CASE(all_materials) {
  auto const& t = job_table();
  BOOST_CHECK_EQUAL(t.size(), static_cast<std::size_t>(gGeoManager->GetListOfMaterials()->GetSize()));
  BOOST_CHECK_EQUAL(t.size(), n_materials);
  auto const names = t.names();
  BOOST_REQUIRE_EQUAL(names.size(), t.size());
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

// Density, X0 and Z/A are those of the geometry, computed as in branch 155 (bit for bit), for every material.
BOOST_AUTO_TEST_CASE(geometry_quantities_as_155) {
  auto const& t = job_table();
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto const* m = static_cast<const TGeoMaterial*>(next())) {
    auto const& p = t.at(m->GetName());
    BOOST_CHECK_EQUAL(p.density, density_155(*m));
    BOOST_CHECK_EQUAL(p.radiation_length, m->GetRadLen());
    BOOST_CHECK_EQUAL(p.z_over_a, z_over_a_155(elements_155(*m)));
  }
}

// I and the Sternheimer parameters are those of the Geant4 material built by the table, for every material, except
// that parameters with x0 >= x1 are replaced by no correction: only Vac (1.2e-11 g/cm3) in this geometry, see
// material_table.cpp. The Geant4 materials have the density of the geometry and the prefixed name.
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

// Graphite: density 2.23 g/cm3 from the geometry, NIST base G4_GRAPHITE. Geant4 takes the Sternheimer parameters of a
// single-element material from the entry of the element (carbon, 2.0 g/cm3), moved to the density of the geometry,
// and then moves them again for the I of G4_GRAPHITE (78 eV) against the element I (81 eV). Branch 155 had the
// G4_GRAPHITE entry unchanged: same I, different parameters.
BOOST_AUTO_TEST_CASE(graphite) {
  auto const& t  = job_table();
  auto const& p  = t.at("Graphite");
  auto const& gm = geo_material("Graphite");
  BOOST_CHECK(t.origin("Graphite") == origin::nist_base);
  BOOST_CHECK_LT(std::abs(CLHEP::e_SI / e_si_2019 - 1.), s_density_unit_tolerance);
  BOOST_CHECK_CLOSE_FRACTION(p.density, 2.23, s_density_unit_tolerance);
  check_155_is_entry("Graphite", "G4_GRAPHITE");
  BOOST_CHECK_EQUAL(p.mean_excitation, values_155.at("Graphite").i_ev * CLHEP::eV);

  auto* nist        = G4NistManager::Instance();
  double const corr = std::log(nist->GetNominalDensity(6) / gm.GetDensity());
  double const i0   = element_i(6);
  auto const e      = entry(G4IonisParamMat::GetDensityEffectData()->GetElementIndex(6, kStateSolid));
  check_close(p.sternheimer, moved(e, corr, 2. * std::log(p.mean_excitation / i0)));
  BOOST_TEST_MESSAGE("Graphite: carbon entry moved by ln(rho_C/rho) = " << corr << " and 2 ln(I/I_C) = "
                                                                        << 2. * std::log(p.mean_excitation / i0));
  print_vs_155("Graphite", p);
}

// C3H6 and Mylar: NIST bases G4_POLYPROPYLENE and G4_MYLAR. Geant4 takes the entry of the base material, moved to
// the density of the geometry, with a recomputed for these insulators, and then moves it for the I of the base
// against the Bragg-rule I of the new material. Branch 155 had the entry unchanged.
BOOST_AUTO_TEST_CASE(c3h6_and_mylar) {
  auto const& t = job_table();
  for (auto const& [name, nist] :
       std::map<std::string, std::string>{{"C3H6", "G4_POLYPROPYLENE"}, {"Mylar", "G4_MYLAR"}}) {
    BOOST_TEST_CONTEXT(name) {
      auto const& p    = t.at(name);
      auto const& gm   = geo_material(name);
      auto const* base = G4NistManager::Instance()->FindOrBuildMaterial(nist);
      BOOST_REQUIRE(base);
      BOOST_CHECK(t.origin(name) == origin::nist_base);
      check_155_is_entry(name, nist);
      BOOST_CHECK_EQUAL(p.mean_excitation, values_155.at(name).i_ev * CLHEP::eV);
      double const corr = std::log(base->GetDensity() / gm.GetDensity());
      double const i0   = bragg_i(*base);
      auto const e      = entry(G4IonisParamMat::GetDensityEffectData()->GetIndex(nist));
      check_close(p.sternheimer, moved(e, corr, 2. * std::log(p.mean_excitation / i0)));
      BOOST_TEST_MESSAGE(name << ": entry moved by ln(rho_base/rho) = " << corr
                              << " and 2 ln(I/I_Bragg) = " << 2. * std::log(p.mean_excitation / i0));
      print_vs_155(name, p);
    }
  }
}

// A gas mixture and an alloy, with no NIST equivalent: Geant4 material from the composition, I from the Bragg rule of
// Geant4 over the NIST elements, so between the smallest and the largest I of the elements; Z/A from the geometry.
BOOST_AUTO_TEST_CASE(composition_materials) {
  auto const& t = job_table();
  for (auto const* name : {"driftGas", "SSteel304"}) {
    BOOST_TEST_CONTEXT(name) {
      auto const& p  = t.at(name);
      auto const& gm = geo_material(name);
      BOOST_CHECK(t.origin(name) == origin::composition);
      auto const f = fractions(gm);
      BOOST_CHECK_CLOSE_FRACTION(p.mean_excitation, bragg_i(f), s_rounding);
      double lo = 1e300, hi = 0.;
      for (auto const& [z, w] : f) {
        lo = std::min(lo, element_i(z));
        hi = std::max(hi, element_i(z));
      }
      BOOST_CHECK_GT(p.mean_excitation, lo);
      BOOST_CHECK_LT(p.mean_excitation, hi);
      BOOST_CHECK_EQUAL(p.z_over_a, z_over_a_155(elements_155(gm)));
      BOOST_CHECK(p.sternheimer.enabled());
      BOOST_TEST_MESSAGE(name << ": I " << p.mean_excitation / CLHEP::eV << " eV, elements from " << lo / CLHEP::eV
                              << " to " << hi / CLHEP::eV << " eV, Z/A " << p.z_over_a << ", C "
                              << p.sternheimer.c_bar);
    }
  }
}

// The composition check: Air of the geometry has the fractions of N2, O2, Ar by volume used as mass fractions and no
// carbon, so it differs from G4_AIR and gets its parameters from its composition; the scintillators differ from
// G4_PLASTIC_SC_VINYLTOLUENE by less than the tolerance and use it.
BOOST_AUTO_TEST_CASE(composition_check) {
  auto const& t = job_table();
  BOOST_CHECK(t.origin("Air") == origin::composition);
  BOOST_CHECK_CLOSE_FRACTION(t.at("Air").mean_excitation, bragg_i(fractions(geo_material("Air"))), s_rounding);
  for (auto const* name : {"Scintillator", "PVT"}) {
    BOOST_CHECK(t.origin(name) == origin::nist_base);
  }
  // Every name of the NIST table that is in the geometry: same elements and fractions within the tolerance exactly
  // when the origin is the NIST base
  for (auto const& eq : sand::material_table::nist_equivalents()) {
    std::string const name(eq.geometry);
    if (!t.find(name)) {
      continue;
    }
    auto const* base = G4NistManager::Instance()->FindOrBuildMaterial(std::string(eq.nist));
    BOOST_REQUIRE(base);
    std::map<int, double> fb;
    for (std::size_t i = 0; i != base->GetNumberOfElements(); ++i) {
      fb[base->GetElement(static_cast<int>(i))->GetZasInt()] += base->GetFractionVector()[i];
    }
    auto const fg = fractions(geo_material(name));
    bool same     = fg.size() == fb.size();
    for (auto const& [z, w] : fg) {
      same = same && fb.count(z) && std::abs(fb.at(z) - w) <= sand::material_table::s_composition_tolerance;
    }
    BOOST_CHECK_MESSAGE((t.origin(name) == origin::nist_base) == same,
                        name << ": origin " << sand::material_table::to_string(t.origin(name)));
  }
}

// The vacua, made of air: composition and I from the Bragg rule. Vac (1.2e-11 g/cm3) has no density effect, since the
// Geant4 parameters are out of range (x0 >= x1); Vacuum_cryo (1.15e-8 g/cm3) is just above the limit and keeps them.
BOOST_AUTO_TEST_CASE(vacua) {
  auto const& t = job_table();
  for (auto const* name : {"Vac", "Vacuum_cryo"}) {
    auto const& p = t.at(name);
    BOOST_CHECK(t.origin(name) == origin::composition);
    BOOST_CHECK_CLOSE_FRACTION(p.mean_excitation, bragg_i(fractions(geo_material(name))), s_rounding);
  }
  BOOST_CHECK(!t.at("Vac").sternheimer.enabled());
  auto const& cryo = t.at("Vacuum_cryo").sternheimer;
  BOOST_CHECK(cryo.enabled());
  BOOST_CHECK_LT(cryo.x0, cryo.x1);
  BOOST_TEST_MESSAGE("Vacuum_cryo: C " << cryo.c_bar << ", x0 " << cryo.x0 << ", x1 " << cryo.x1);
}

// A name not in the table: at() and origin() throw with the name, find() returns nullptr.
BOOST_AUTO_TEST_CASE(unknown_name) {
  auto const& t = job_table();
  BOOST_CHECK(t.find("Unobtainium") == nullptr);
  BOOST_CHECK_THROW((void)t.at("Unobtainium"), sand::material_table::unknown_material);
  BOOST_CHECK_THROW((void)t.origin("Unobtainium"), sand::material_table::unknown_material);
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
  BOOST_CHECK_EQUAL(sand::material_table::to_string(origin::nist_base), "nist_base");
  BOOST_CHECK_EQUAL(sand::material_table::to_string(origin::composition), "composition");
}

BOOST_AUTO_TEST_SUITE_END()

FIX_TEST_EXIT
