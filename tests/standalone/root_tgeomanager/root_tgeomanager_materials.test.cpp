#define BOOST_TEST_MODULE root_tgeomanager_materials
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

#include <CLHEP/Units/SystemOfUnits.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TList.h>

#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// sand::root_tgeomanager::materials() on the geometry of the sandreco data in the image (the same file as the
// framework tests and the geoinfo standalone test).
#ifndef SAND_IMAGE_DATA_DIR
#  error "SAND_IMAGE_DATA_DIR must be defined"
#endif

using sand::root_tgeomanager;

namespace {
  std::string const data_dir = SAND_IMAGE_DATA_DIR;
  std::string const edep     = data_dir + "/test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root";

  /// The job context, with the geometry as a global: one root_tgeomanager for the whole test program.
  ufw::context& context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ufw::config::set_basepath(data_dir);
      ctx.init(ufw::json{{"globals", {{"sand::root_tgeomanager", {{"geometry", edep}}}}}, {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

  /// The global root_tgeomanager, seen only through a const reference.
  const root_tgeomanager& geomanager() { return context().instance<root_tgeomanager>(); }

  /// The material list of the TGeoManager, read through ROOT directly: only for the comparison in this test.
  const TList& root_material_list() {
    geomanager();
    BOOST_REQUIRE(gGeoManager);
    BOOST_REQUIRE(gGeoManager->GetListOfMaterials());
    return *gGeoManager->GetListOfMaterials();
  }

  // The geometry files store densities in Geant4 internal units, written with the 2019 SI elementary charge
  // (e = 1.602176634e-19 C). The CLHEP of the container (Geant4 10.6.3) uses e = 1.602176487e-19 C, so its
  // g/cm3 is larger by 9.2e-8 relative than the factor of the files. 1e-7 covers this difference, and nothing else.
  double constexpr density_unit_tolerance = 1e-7;
} // namespace

// materials() is const and returns read-only pointers.
static_assert(
    std::is_same_v<decltype(std::declval<const root_tgeomanager&>().materials()), std::vector<const TGeoMaterial*>>,
    "materials() must be callable on a const root_tgeomanager and return const pointers");

// Same materials as the TGeoManager, in its order, none null, names unique.
BOOST_AUTO_TEST_CASE(same_list_as_the_tgeomanager) {
  auto const materials = geomanager().materials();
  auto const& list     = root_material_list();
  BOOST_REQUIRE_EQUAL(materials.size(), static_cast<std::size_t>(list.GetSize()));
  BOOST_REQUIRE(!materials.empty());
  std::set<std::string> names;
  for (std::size_t i = 0; i != materials.size(); ++i) {
    BOOST_REQUIRE(materials[i] != nullptr);
    BOOST_CHECK(materials[i] == list.At(static_cast<int>(i)));
    BOOST_CHECK_MESSAGE(names.insert(materials[i]->GetName()).second,
                        "duplicate material name " << materials[i]->GetName());
  }
}

// Graphite is in the list, with its density of 2.23 g/cm3 in Geant4 internal units.
BOOST_AUTO_TEST_CASE(graphite_density) {
  auto const materials         = geomanager().materials();
  TGeoMaterial const* graphite = nullptr;
  for (auto const* m : materials) {
    if (std::string(m->GetName()) == "Graphite") {
      graphite = m;
    }
  }
  BOOST_REQUIRE_MESSAGE(graphite != nullptr, "Graphite not found among " << materials.size() << " materials");
  BOOST_CHECK_CLOSE_FRACTION(graphite->GetDensity(), 2.23 * CLHEP::g / CLHEP::cm3, density_unit_tolerance);
}
