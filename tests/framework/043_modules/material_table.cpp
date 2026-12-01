#include <material/material_properties.hpp>
#include <material/material_table.hpp>

#include <ufw/config.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <string>

namespace sand::test {

  /**
   * Check sand::material_table in a job: the table built from the globals with the geometry of
   * sand::root_tgeomanager, read by a process at every event.
   *
   * The checks are a subset of those of tests/standalone/material/material_table.test.cpp, with the geometry of
   * tests/framework/043_material_table.json: the number of materials, Graphite from its NIST base with the density of
   * the geometry and I of G4_GRAPHITE, driftGas and Air from their composition, Vac without density effect, and the
   * error for a missing name. The properties of a few materials are logged.
   *
   * Configuration: none.
   */
  class material_table : public ufw::process {
   public:
    material_table() : process({}, {}) {}
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    const sand::material_table* m_first = nullptr; ///< The table seen at the first event
  };

  namespace {
    using origin = sand::material_table::ionisation_origin;

    /// Number of materials of the geometry of the job
    std::size_t constexpr n_materials = 33;

    /// Relative tolerance on a density of the file against its nominal value, as in the standalone test (the unit of
    /// the files and CLHEP's g/cm3 differ by 9.2e-8, see src/data/common/material/README.md)
    double constexpr density_unit_tolerance = 1e-7;

    void log(const sand::material_table& t, const std::string& name) {
      auto const& p = t.at(name);
      UFW_INFO("sand::test::material_table: {}: {:.6g} g/cm3, X0 {:.6g} mm, Z/A {:.6f}, I {:.4g} eV, C-bar {:.5g}, "
               "x0 {:.5g}, x1 {:.5g}, a {:.5g}, k {:.5g}, delta0 {:.3g}, origin {}.",
               name, p.density, p.radiation_length, p.z_over_a, p.mean_excitation / CLHEP::eV, p.sternheimer.c_bar,
               p.sternheimer.x0, p.sternheimer.x1, p.sternheimer.a, p.sternheimer.k, p.sternheimer.delta0,
               sand::material_table::to_string(t.origin(name)));
    }
  } // namespace

  void material_table::configure(const ufw::config& cfg) { process::configure(cfg); }

  void material_table::run() {
    auto const& t = instance<sand::material_table>();
    if (m_first) {
      UFW_ASSERT(m_first == &t, "the table is not the same object at every event");
      return;
    }
    m_first = &t;

    UFW_ASSERT(t.size() == n_materials, "{} materials, expected {}", t.size(), n_materials);

    auto const& g = t.at("Graphite");
    UFW_ASSERT(t.origin("Graphite") == origin::nist_base, "Graphite is not from its NIST base");
    UFW_ASSERT(std::abs(g.density / 2.23 - 1.) < density_unit_tolerance, "Graphite density {} g/cm3", g.density);
    UFW_ASSERT(g.mean_excitation == 78. * CLHEP::eV, "Graphite I = {} eV, expected 78 eV (G4_GRAPHITE)",
               g.mean_excitation / CLHEP::eV);
    UFW_ASSERT(g.sternheimer.enabled(), "Graphite without density effect");

    auto const& gas = t.at("driftGas");
    UFW_ASSERT(t.origin("driftGas") == origin::composition, "driftGas is not from its composition");
    // Bragg rule between the I of carbon (81 eV) and argon (188 eV), the extremes of its elements
    UFW_ASSERT(gas.mean_excitation > 81. * CLHEP::eV && gas.mean_excitation < 188. * CLHEP::eV, "driftGas I = {} eV",
               gas.mean_excitation / CLHEP::eV);

    UFW_ASSERT(t.origin("Air") == origin::composition, "Air of the geometry passed the composition check of G4_AIR");
    UFW_ASSERT(!t.at("Vac").sternheimer.enabled(), "Vac has a density effect");

    UFW_ASSERT(t.find("Unobtainium") == nullptr, "find() of a missing name");
    bool thrown = false;
    try {
      (void)t.at("Unobtainium");
    } catch (const sand::material_table::unknown_material&) {
      thrown = true;
    }
    UFW_ASSERT(thrown, "no error for a missing name");

    for (auto const* name : {"Graphite", "C3H6", "Mylar", "driftGas", "Air", "Vac"}) {
      log(t, name);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::material_table)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::material_table)
