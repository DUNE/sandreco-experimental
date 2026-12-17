/**
 * @file material_gdml_check.cpp
 * @brief Manual check, not a ctest test: sand::material_table against the materials that Geant4 built from the GDML
 *        of the simulation.
 *
 * Usage: material_gdml_check <geometry.gdml> <edep-sim geometry.root>
 *
 * The ROOT file is the geometry written by edep-sim when it simulated with that GDML (an edep-sim output file, or the
 * geometry extracted from it). The program builds sand::material_table from the ROOT geometry, then reads the GDML
 * with G4GDMLParser, which builds the Geant4 materials as the simulation did, under the names of the GDML. For every
 * material of the table it prints I and the six Sternheimer parameters of both, and the largest differences.
 *
 * It is built with the tests, so that it follows the library, but ctest does not run it: reading a whole GDML
 * geometry takes minutes and the GDML of the validation samples is not in the image. The numbers are in
 * src/data/common/material/README.md.
 */

#include <material/material_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <G4GDMLParser.hh>
#include <G4IonisParamMat.hh>
#include <G4Material.hh>

#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <geometry.gdml> <edep-sim geometry.root>\n", argv[0]);
    return 2;
  }
  std::string const gdml = argv[1];
  std::string const root = argv[2];

  ufw::context ctx;
  ctx.init(ufw::json{
      {"globals", {{"sand::root_tgeomanager", {{"geometry", root}}}, {"sand::material_table", ufw::json::object()}}},
      {"contexts", {{"keys", 1}}}});
  ctx.before_run();
  auto const& table = ufw::context::current()->instance<sand::material_table>();

  auto const start = std::chrono::steady_clock::now();
  G4GDMLParser parser;
  parser.Read(gdml, false);
  double const seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  std::printf("GDML read in %.0f s; %zu materials in the table\n\n", seconds, table.size());

  std::printf("%-22s %8s %8s %10s %9s %9s %10s %10s %10s %10s %3s\n", "material", "I_table", "I_sim", "dlnI", "C_table",
              "C_sim", "dC", "dx0", "dx1", "da", "k,d0");
  double worst_i = 0., worst_c = 0., worst_x = 0., worst_a = 0.;
  std::string worst_i_name, worst_c_name;
  int missing = 0, k_d0_differ = 0;
  for (auto const& name : table.names()) {
    auto const* sim = G4Material::GetMaterial(name, false);
    if (!sim) {
      std::printf("%-22s not in the GDML\n", name.c_str());
      ++missing;
      continue;
    }
    auto const& p   = table.at(name);
    auto const& ion = *sim->GetIonisation();
    double const di = std::log(p.mean_excitation / ion.GetMeanExcitationEnergy());
    if (std::abs(di) > worst_i) {
      worst_i      = std::abs(di);
      worst_i_name = name;
    }
    if (!p.sternheimer.enabled()) {
      std::printf("%-22s %8.3f %8.3f %10.2e   no density effect in the table; simulation C %.4f x0 %.4f x1 %.4f\n",
                  name.c_str(), p.mean_excitation / CLHEP::eV, ion.GetMeanExcitationEnergy() / CLHEP::eV, di,
                  ion.GetCdensity(), ion.GetX0density(), ion.GetX1density());
      continue;
    }
    auto const& d   = p.sternheimer;
    double const dc = d.c_bar - ion.GetCdensity();
    double const x0 = d.x0 - ion.GetX0density();
    double const x1 = d.x1 - ion.GetX1density();
    double const da = d.a - ion.GetAdensity();
    bool const same = d.k == ion.GetMdensity() && d.delta0 == ion.GetD0density();
    k_d0_differ += same ? 0 : 1;
    if (std::abs(dc) > worst_c) {
      worst_c      = std::abs(dc);
      worst_c_name = name;
    }
    worst_x = std::max({worst_x, std::abs(x0), std::abs(x1)});
    worst_a = std::max(worst_a, std::abs(da / d.a));
    std::printf("%-22s %8.3f %8.3f %10.2e %9.5f %9.5f %10.2e %10.2e %10.2e %10.2e %3s\n", name.c_str(),
                p.mean_excitation / CLHEP::eV, ion.GetMeanExcitationEnergy() / CLHEP::eV, di, d.c_bar,
                ion.GetCdensity(), dc, x0, x1, da, same ? "=" : "!=");
  }
  std::printf("\nlargest |ln(I/I_sim)| %.3e (%s), |dC| %.3e (%s), |dx| %.3e, |da/a| %.3e; k or delta0 different in %d, "
              "missing in the GDML %d\n",
              worst_i, worst_i_name.c_str(), worst_c, worst_c_name.c_str(), worst_x, worst_a, k_d0_differ, missing);
  std::fflush(stdout);
  // Skip the static destructors of Geant4 and ROOT, as the standalone tests do
  std::_Exit(missing == 0 && k_d0_differ == 0 ? 0 : 1);
}
