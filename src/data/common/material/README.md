# material

The material of sandreco: the properties of a material for the energy loss and the multiple scattering of charged
particles, the thin layers a track crosses, the source of those layers (`sand::material_budget`) with its lookup object
kept by each caller (`sand::material_probe`), and the table of the properties of every material of the geometry of the
job (`sand::material_table`), with the mean excitation energy and the density effect parameters from Geant4.

The directory has two libraries, both with headers included as `<material/...>`:

| Library | Content | Depends on |
|---|---|---|
| `sand_material` | the types: `material_properties`, `density_effect`, `material_layer`, `material_budget`, `material_probe`, `fixed_material_budget`, `layer_in_interval()` | ufw, `ROOT::GenVector` (for `sand::pos_3d`) |
| `sand_material_table` | the global complex data `sand::material_table` | `sand_material`; privately `sand_root_tgeomanager`, `ROOT::Geom` and the Geant4 materials library (`Geant4::G4materials`, which brings `G4global`, `G4intercoms` and `G4clhep`) |

The core of the tracker Kalman filter (`kalman/` of `sand_tracker_kalman_engine`,
[docs/kalman](../../../../docs/kalman/README.md), [Material
effects](../../../../docs/kalman/propagation.md#material-effects)) includes the material types of `sand_material` only
(ctest `kalman_core_includes`), so it reads neither a geometry nor Geant4. The physics of the material effects
(Highland, Bethe-Bloch, the material step) stays in the Kalman library.

Units: those of sandreco (CLHEP: mm, MeV), positions in the global frame of the geometry, with two exceptions in
`material_properties`: the density in g/cm3 and <Z/A> in mol/g, the units of the PDG tables, because their CLHEP
internal values are not readable numbers (`CLHEP::g` is about 6.2e21 MeV ns^2/mm^2). Only their product enters the
Bethe-Bloch formula, where the mass unit cancels.

## Types

Declared in `material/material_properties.hpp`:

| Type | Members |
|---|---|
| `sand::density_effect` | Sternheimer parameters `a`, `k`, `x0`, `x1`, `c_bar`, `delta0`; `enabled()` is `c_bar != 0`; `density_effect{}` means no correction |
| `sand::material_properties` | `name`, `density` [g/cm3], `radiation_length` [mm], `z_over_a` [mol/g], `mean_excitation` [MeV], `sternheimer` |
| `sand::material_layer` | `z` (centre) [mm], `thickness` [mm], `material` (a `material_properties`) |

With X = log10(beta gamma), the density effect correction is delta = 2 ln(10) X - c_bar + a (x1 - X)^k for
x0 <= X < x1, 2 ln(10) X - c_bar above x1 and delta0 10^(2 (X - x0)) below x0 (Sternheimer, Berger and Seltzer,
At. Data Nucl. Data Tables 30 (1984) 261). The numeric members are zero-initialised, as the layers of the Kalman
filter were before these types; code that builds them by hand sets every member.

Declared in `material/material_budget.hpp`:

| Member | Description |
|---|---|
| `virtual std::unique_ptr<lookup_state> material_budget::make_lookup_state() const` | lookup state for a new caller; the default returns nullptr (no state) |
| `virtual std::vector<material_layer> material_budget::crossed_layers(lookup_state*, const pos_3d& position, double tx, double ty, int direction, double z_target) const` | the layers crossed, see below |
| `virtual std::string material_budget::description() const` | one line for the log |
| `material_probe()`, `explicit material_probe(const material_budget&)` | an unbound probe; a probe bound to a budget, with its own lookup state |
| `std::vector<material_layer> material_probe::crossed_layers(const pos_3d&, double tx, double ty, int direction, double z_target)` | the query, with the state of the probe; throws if unbound |
| `explicit material_probe::operator bool() const` | whether the probe is bound |
| `explicit fixed_material_budget(std::vector<material_layer>)` | a fixed list of layers, independent of x, y and of the slopes |
| `bool layer_in_interval(double z_layer, double z_from, double z_to, int direction)` | the interval convention below |

**The query.** The material does not know the state of a track fit: a query gives the starting position (mm, global
frame), the slopes tx = dx/dz and ty = dy/dz, the direction of motion along z (+1 or -1) and the target plane. The
result is the layers whose centre lies between `position.z()` and `z_target`, ordered from `position.z()` towards
`z_target`. With lo and hi the smaller and the larger of the two planes, a layer is crossed if its centre is in
(lo, hi] for direction +1 and in [lo, hi) for direction -1: a layer on a plane belongs to the segment that reaches the
plane along the motion, so a propagation and its reverse cross the same layers, and no layer is counted twice.

## Budget and probe

The budget is shared by all its callers and immutable after construction. A caller keeps a `material_probe` bound to
it and reuses it for its queries, as it keeps a `sand::field_probe` for the field
([magnetic_field](../magnetic_field/README.md)).

**Why a probe.** An implementation that walks the geometry has a navigator, whose state changes at every query, so it
cannot live in the shared budget. The budget makes one state per caller with `make_lookup_state()` when a probe is
bound, and the probe holds it and passes it back at each query. For an implementation without state, such as
`fixed_material_budget`, the state is nullptr and the probe simply forwards the query. Code written with a probe does
not change when an implementation with state arrives.

**Threads.** One probe per caller and per thread; a probe must not be used from several threads at once. This is the
rule even if a probe has no state today. The budget is immutable and can be read from any thread.

**Lifetime.** A probe refers to the budget it is bound to and must not outlive it. It is movable, not copyable (the
state moves with it); a default-constructed or moved-from probe is unbound: `crossed_layers()` throws `ufw::exception`
and `operator bool` is false. A budget is not copyable, as `sand::magnetic_field`.

```cpp
#include <material/material_budget.hpp>

sand::fixed_material_budget const budget(layers); // the layers, in any order
sand::material_probe probe(budget);               // one per caller, kept across queries
auto const crossed = probe.crossed_layers(sand::pos_3d(x, y, z), tx, ty, direction, z_target);
```

The Kalman library takes the probe: `propagate(state, z_target, hyp, field_probe, material_probe,
traversed_radiation_lengths, config)`, `daf_fit(...)` and `session::propagate()`, `session::fit()`.

The radiation lengths (x / X0) crossed along a straight line from the plane of the position to `z_target`, the sum of
L / X0 of the crossed layers with L = thickness * sqrt(1 + tx^2 + ty^2):

```cpp
double const t = probe.radiation_lengths(sand::pos_3d(x, y, z), tx, ty, direction, z_target);
```

As in `crossed_layers()`, the line starts at the position, on its plane z; the layers on the two planes follow the
interval rule of `crossed_layers()`, which depends on the direction of motion only, so the result does not depend on
which plane is the start. The base class implements it on top of `crossed_layers()`, so every model has it; a model
that walks the geometry can override it. The Kalman library uses it for the logarithm of the Highland formula: the
radiation lengths traversed by the track in a fit, approximated by the material along the straight line of the seed
from the first to the last site, and those of a propagation outside a fit.

## `sand::material_table`

A global, unique complex data object: built once per job from the `"globals"` section, after
`sand::root_tgeomanager`, and read-only afterwards, as `sand::particle_table`.

```json
"globals" : {
  "sand::root_tgeomanager" : { "geometry" : "..." },
  "sand::material_table" : {}
}
```

**Configuration.** An empty object. There are no keys for now, and any key is rejected (`unknown key '...'`), as is a
value that is not an object.

**Interface.**

| Member | Description |
|---|---|
| `const material_properties& at(const std::string& name) const` | the properties; throws `material_table::unknown_material`, with the name, if missing |
| `const material_properties* find(const std::string& name) const` | the properties, or nullptr |
| `std::size_t size() const`, `std::vector<std::string> names() const` | the materials, in the order of the geometry |

**Principle: the parameters of the simulation.** The GDML of SAND defines every material by its composition, under
its own name, not as a NIST material. In the simulation Geant4 therefore computed I and the Sternheimer parameters from
that composition, not from its NIST entries (G4_GRAPHITE, G4_POLYPROPYLENE, G4_MYLAR, ...). The table does the same,
so that the reconstruction uses the description of the simulation: one description of each material for both. A
material described badly (Air below, for example) is corrected in the GDML, for the simulation and the reconstruction
together; the table has no table of its own.

**Sources.** The constructor takes the materials of the geometry from `sand::root_tgeomanager::materials()`. No
physical number is written in the code:

| Quantity | Source |
|---|---|
| density | `TGeoMaterial::GetDensity()`, in the Geant4 internal units of the edep-sim geometries, divided by `CLHEP::g / CLHEP::cm3` |
| X0 | `TGeoMaterial::GetRadLen()`, in mm |
| <Z/A> | sum over the components of the `TGeoMaterial` of w Z / A (mass fraction w, A in g/mol) |
| I and Sternheimer parameters | `G4IonisParamMat` of a `G4Material` built from the composition of the `TGeoMaterial`, as below |

Density, X0 and <Z/A> are those of the geometry, obtained from the `TGeoMaterial` with the same conversions used by
the geometric description of the tracker stations in `sand::geoinfo`: the density with `CLHEP::g / CLHEP::cm3`, X0
from `GetRadLen()`, <Z/A> from the components. The components of the edep-sim `TGeoMixture`s are isotopes (Graphite has 2, Iron
4, Air 8): they enter <Z/A> as they are.

**The Geant4 material** of each geometry material, built as the GDML reader of Geant4
(`G4GDMLReadMaterials::MaterialRead()`) built it in the simulation:

- one element per Z, the NIST element of natural abundance (`G4NistManager::FindOrBuildElement(Z)`), with the sum of
  the mass fractions of the isotopes of that Z;
- the density of the geometry, passed as it is in Geant4 units;
- the state of the `TGeoMaterial`: edep-sim writes the state of the Geant4 material, which the GDML reader chose from
  the density (the GDML of SAND gives no state: gas below `kGasThreshold`, 10 mg/cm3, solid above);
- the temperature and pressure that the GDML reader gives a material without them, `CLHEP::STP_Temperature`
  (273.15 K) and `CLHEP::STP_Pressure`, not the defaults of the `G4Material` constructor (NTP temperature, 293.15 K).
  For gases Geant4 moves the parameters for the density at STP, so this matters: with the reader's temperature C-bar
  is lower by ln(293.15 / 273.15) = 0.0707 than with the constructor defaults, and x0, x1 by 0.0307;
- the name `sand_material_table/<name>` (see below).

Geant4 computes I with the Bragg rule over the elements (or takes the I of the element for a single element), and the
Sternheimer parameters with the rules of Geant4 10.6.3 (`G4IonisParamMat::ComputeDensityEffectParameters()`): a
single-element material takes the entry of its element in `G4DensityEffectData` if the state matches, moved for the
density; a compound where one element has more than 90% of the atoms takes the entry of that element; otherwise the
recipe of Sternheimer and Peierls (1971), from I and the plasma energy, for condensed materials and gases.

**Names and tabulated values.** Geant4 looks up tabulated values by material name: in
`ComputeDensityEffectParameters()` the Sternheimer parameters (`G4DensityEffectData::GetIndex(name)`), in
`FindMeanExcitationEnergy()` I, from the same table by name and from a table of chemical formulas. Checked in the
sources of Geant4 10.6.3:

- the 278 names of `G4DensityEffectData` are NIST names (`G4_...`, and one `N-PROPYL_ALCOHOL`); none of the 101
  material names of the GDML of the validation samples is among them, nor any name with the prefix
  `sand_material_table/`. So the material of the table and that of the simulation take the same path;
- the GDML reader never sets a chemical formula (it reads only the name, Z and state attributes of a material, and
  ignores `formula`), and neither does the table: the lookup by formula does not apply;
- the element lookups (I of the element, `GetElementIndex(Z, state)`) depend on Z and the state only, not on names.

If a geometry material had the name of a tabulated material, the simulation would have used the tabulated values and
the table would not: the table writes a warning for it (none in SAND), and the standalone test checks every name.

**Agreement with the simulation**, with `material_gdml_check` (a manual check, below) on the geometry of the
validation samples: Geant4 reads the GDML with `G4GDMLParser` and its materials are compared with the table.

- k and delta0 are equal for all 30 materials. The materials that take a tabulated element entry (the single elements
  Iron, Aluminum, Copper, Lead, Graphite, Gold, Carbon_fiber, Silicon, NitrogenGas and GAr, and SteelTMS, where iron
  has more than 90% of the atoms) have the same I and parameters up to 9.2e-8 on C-bar, the density unit below.
- The other differences come from the masses of the elements: the GDML gives its own (nitrogen 14.0671 g/mol against
  14.0067 of the natural element; zinc as Zn-64 only, 63.93 against 65.38; boron as B-11 only), where the table uses
  the NIST elements. The mass enters the number of atoms per volume, so the electron density and the weights of the
  Bragg rule. Largest differences: ln I 1.6e-3 (G10 and FR4, zinc and boron), C-bar 3.6e-3 (Air and the vacua,
  nitrogen), x0 1.2e-3, a 8e-3 relative (Vacuum_cryo, where x1 - x0 is small). On the Bethe-Bloch dE/dx of a muon
  between 0.1 and 10 GeV/c (the formula of the Kalman library) they are at most 1.9e-4 (G10, FR4), 4e-5 for Air.
- The standalone test makes the same comparison without the GDML, with a material built from the isotopes that
  edep-sim wrote in the geometry. Their masses keep the single isotopes of zinc and boron, but not the nitrogen mass of
  the GDML (an element given by Z and A gets the natural isotopes in Geant4, and the file has those). With the masses
  of the NIST elements instead, the result is the table bit for bit.

**Differences from the NIST entries**, for whoever maintains the geometry: the table (the GDML composition) against the
NIST material of Geant4 with the density of the geometry (`G4NistManager::BuildMaterialWithNewDensity()`, which moves
the parameters of the entry for the density, and for the I of the entry). The dE/dx column is the Bethe-Bloch formula
of the Kalman library for a muon between 0.1 and 10 GeV/c, with I and the Sternheimer parameters of the table against
those of the NIST material, density and <Z/A> of the geometry in both:

| Material | NIST | I table [eV] | I NIST [eV] | C-bar table | C-bar NIST | dE/dx table / NIST - 1 |
|---|---|---|---|---|---|---|
| Graphite | G4_GRAPHITE | 81 | 78 | 2.884 | 2.808 | -0.35% to -0.01% |
| C3H6 | G4_POLYPROPYLENE | 56.52 | 56.5 | 2.964 | 3.075 | -0.33% to +0.48% |
| Mylar | G4_MYLAR | 75.97 | 78.7 | 3.263 | 3.404 | -0.12% to +1.06% |
| Air | G4_AIR | 85.16 | 85.7 | 10.496 | 10.580 | -0.13% to +0.07% |

- Graphite: the GDML builds it from carbon, so it has the I of the carbon element, 81 eV, against 78 eV of
  G4_GRAPHITE, and the Sternheimer parameters of amorphous carbon moved to 2.23 g/cm3. Geant4 would use the carbon
  entry for G4_GRAPHITE at another density too (a single element), so the C-bar difference is mostly the I.
- C3H6 and Mylar: the Bragg-rule I of the composition and the Sternheimer-Peierls recipe, instead of the I and the
  fitted parameters of the NIST entry.
- Air: the GDML uses the fractions of N2, O2 and Ar by volume (0.781, 0.209, 0.009) as mass fractions, and has no
  carbon (G4_AIR: N 0.755, O 0.232, Ar 0.013, C 0.0001 by mass); its density, 1.225 mg/cm3, is that of 15 C, and
  nitrogen has the mass 14.0671 g/mol (above). Its <Z/A> from the geometry, 0.49935 mol/g, against 0.49919 of G4_AIR,
  is not part of the dE/dx column.

**The vacua.** For gases with C-bar >= 13.804 the Sternheimer-Peierls recipe sets x1 = 5 and x0 = 0.326 C-bar - 2.5,
so x0 >= x1 above C-bar of about 23, that is for air below about 5e-9 g/cm3. In the SAND geometry this is Vac
(1.2e-11 g/cm3, C-bar 28.9, x0 6.93); Vacuum_cryo (1.15e-8 g/cm3) has C-bar 22.07, x0 4.70 < x1 = 4.98 and keeps
its parameters. With x0 >= x1 the intermediate region is empty and the parameters are outside the range of the
recipe: Geant4 gives delta = 0 for X < x0 and 2 ln(10) X - C-bar above, while the ordering of the PDG formula
(X >= x1 first) would give a negative delta between x1 and x0. The table stores no correction, `density_effect{}`
(`enabled()` false), which is what Geant4 gives for beta gamma < 10^x0 (about 1e7), and writes it in the log. The
energy loss in these materials is negligible anyway. No other mark distinguishes the vacua.

**Correspondence with Geant4** (`G4IonisParamMat`, Geant4 10.6.3; parameters dimensionless, I in Geant4 internal
units, MeV = 1):

| `material_properties` | Geant4 |
|---|---|
| `mean_excitation` | `GetMeanExcitationEnergy()` [MeV] |
| `sternheimer.a` | `GetAdensity()` |
| `sternheimer.k` | `GetMdensity()` |
| `sternheimer.x0` | `GetX0density()` |
| `sternheimer.x1` | `GetX1density()` |
| `sternheimer.c_bar` | `GetCdensity()` (C-bar, positive; written -C in the tables) |
| `sternheimer.delta0` | `GetD0density()` |

**Names and lifetime in Geant4.** The Geant4 materials of the table are named `sand_material_table/<name>`, so that
they do not collide with the materials of the same names that the GRAIN part of a job (`geant_gdml_parser`) builds in
the same process from the GDML. The material registry of Geant4 is global to the process and a name cannot be used
twice, so the table is built only once per process, when the global data is created; a second construction throws.
The Geant4 materials belong to the Geant4 material table, which deletes them at the end of the process.

**Geant4 data files.** Building NIST elements does not need the external data files of Geant4 (the `G4*DATA`
variables): the standalone test passes with all of them removed from the environment.

**Log.** One line per material, with name, density, X0, <Z/A>, I and C-bar, and a line for each material whose
density effect is dropped:

```
sand::material_table: Graphite: density 2.23 g/cm3, X0 191.466 mm, Z/A 0.499587 mol/g, I 81 eV, C-bar 2.8836.
```

**Densities of the files and CLHEP.** The edep-sim geometries store densities in the internal units of the Geant4
that wrote them, where 1 g/cm3 is 1 / e_SI, with e_SI the electron charge in coulomb of that Geant4's CLHEP. The
conversion here uses the CLHEP sandreco is built against (Geant4 10.6.3), so it is exact only when both use the same
electron charge. Today they differ by 9.2e-8 relative (CODATA 2006 value in the CLHEP of Geant4 10.6.3, SI 2019 value
in the files): Graphite has `GetDensity()` = 1.3918565e19, that is 2.2299998 g/cm3 instead of 2.23. This is far below
the uncertainty of any density. The Geant4 materials receive the density of the file as it is, in Geant4 units.

### The materials of the SAND geometry

The 30 materials of `sand_drift1_v2026.03.06_geometry.root` (the geometry of the validation samples), as built by the
table (I in eV; the test geometry of the image, an older version, has 33 materials, among which no SteelTMS but
HP_ArCH4, NomexHoneycomb, PVF and KevlarPrepreg):

| Material | rho [g/cm3] | X0 [mm] | Z/A [mol/g] | I [eV] | C-bar |
|---|---|---|---|---|---|
| Vac | 1.225e-11 | 3.0155e13 | 0.499349 | 85.16 | none |
| Rock | 2.82 | 90.14 | 0.495227 | 130.1 | 3.680 |
| Air | 0.001225 | 301550 | 0.499349 | 85.16 | 10.496 |
| Iron | 7.874 | 17.575 | 0.465613 | 286 | 4.291 |
| Aluminum | 2.7 | 88.93 | 0.481812 | 166 | 4.239 |
| Copper | 8.96 | 14.356 | 0.456453 | 322 | 4.419 |
| Scintillator | 1.05 | 417.97 | 0.540965 | 64.89 | 3.189 |
| Lead | 11.342 | 5.616 | 0.395728 | 823 | 6.203 |
| Air35C | 0.00115 | 321216 | 0.499349 | 85.16 | 10.559 |
| Graphite | 2.23 | 191.47 | 0.499587 | 81 | 2.884 |
| Mylar | 1.39 | 287.41 | 0.520405 | 75.97 | 3.263 |
| driftGas | 0.00182878 | 114817 | 0.458003 | 166.9 | 11.528 |
| Gold | 19.3 | 3.348 | 0.401082 | 790 | 5.576 |
| C3H6 | 0.946 | 473.29 | 0.570380 | 56.52 | 2.964 |
| Carbon_fiber | 1.6 | 266.86 | 0.499587 | 81 | 3.216 |
| Vacuum_cryo | 1.15e-8 | 3.2122e10 | 0.499349 | 85.16 | 22.072 |
| Steel | 7.93 | 17.551 | 0.465982 | 282.4 | 4.258 |
| LAr | 1.4 | 139.64 | 0.450607 | 188 | 5.212 |
| SteelTMS | 7.85 | 17.663 | 0.465775 | 285.2 | 4.294 |
| LowDensityCarbonSteel | 0.754 | 184.25 | 0.465709 | 284.1 | 6.624 |
| SSteel304 | 7.9 | 17.717 | 0.465944 | 280.3 | 4.247 |
| NitrogenGas | 0.0012 | 317931 | 0.499767 | 82 | 10.440 |
| Polyurethane | 0.065 | 6215.6 | 0.532301 | 70.9 | 6.165 |
| G10 | 1.85 | 140.83 | 0.500491 | 119.3 | 3.919 |
| FR4 | 1.85 | 140.83 | 0.500491 | 119.3 | 3.919 |
| Silicon | 2.33 | 93.66 | 0.498575 | 173 | 4.435 |
| EJ280WLS | 1.023 | 429.18 | 0.541600 | 64.68 | 3.208 |
| PSA | 1.18 | 338.43 | 0.534356 | 70.96 | 3.264 |
| PVT | 1.023 | 429.18 | 0.541600 | 64.68 | 3.208 |
| GAr | 0.001784 | 109579 | 0.450607 | 188 | 11.807 |

## Implementations outside the component

- `sand::tracker::kalman::station_material_budget` (`src/data/tracker/kalman_engine/station_material.hpp`): the layers
  of the stations of `tracker_info`, with the properties of `sand::material_table`, held by the Kalman engine
  (`"material_model" : { "type" : "stations" }`), with its probe in each session. See
  [Material models](../../../../docs/kalman/propagation.md#material-models).

## Plans

- A `material_budget` that walks the ROOT geometry, with its navigator in the lookup state of the probe.
- The table could take keys later; today it has none.

## CMake

`target_link_libraries(<target> PRIVATE sand_material)` for the types, `sand_material_table` for the table (it brings
the types). The Kalman core links `sand_material` `PUBLIC`.

## Tests

- `tests/standalone/material/material_types.test.cpp` (links only `sand_material`): the interval of the layers along
  and against the motion and on the planes (the cases moved from the Kalman test), the fixed budget ignoring x, y and
  the slopes, unbound and moved probes, and a budget with lookup state (a counter) showing that two probes of the same
  const budget have separate states and that a moved probe carries its state. The radiation lengths along a straight
  line (suite `radiation_lengths`): the hand sum of thickness / X0 along z for both directions of motion, an inclined
  line with the factor sqrt(1 + tx^2 + ty^2), zero for a range without layers, an empty range and an empty budget, the
  same value from either plane (the interval depends on the direction of motion only), the position passed unchanged
  to `crossed_layers()` as the start of the line (a layer upstream of it not counted), an override of
  `radiation_lengths()` returned by the probe, and an unbound probe that throws. Sums of a few terms: 1e-14 relative.
- `tests/standalone/material/material_table.test.cpp`: the table built in a ufw context with the geometry of the
  image. All the materials, in the order of `root_tgeomanager::materials()` and of the TGeoManager; density, X0 and
  Z/A equal, bit for bit, to a reference computation written in the test with the same conversions (and the Graphite
  density 2.23 g/cm3, within the 1e-7 of the unit difference above); I and the Sternheimer parameters equal to those of the Geant4 materials of the
  table, except for Vac, with the NIST elements, the mass fractions, the state and the STP temperature and pressure;
  no name tabulated in Geant4, with or without the prefix, and no chemical formula; the comparison with the
  simulation: for every material a Geant4 material built as the GDML reader builds it (isotopes of the geometry
  grouped into elements, the name of the geometry, no state, the reader's temperature and pressure), equal to the
  table bit for bit with the masses of the NIST elements, and within a tolerance derived from the element masses
  with the isotopes (delta = largest |ln(A / A_NIST)| of its elements: ln I within delta times the largest
  |ln(I_element / I)| plus delta^2, C-bar, x0, x1 within twice that plus delta, a within the propagation of those
  through its formula; the largest differences found are ln I 1.6e-3, C-bar 1.9e-3 for FR4 and G10, a 6e-4
  relative); the vacua; `at()` of a missing name; a configuration with a key; a second construction.
- `tests/standalone/material/material_gdml_check.cpp`: a manual check, built with the tests but not run by ctest:
  `material_gdml_check <geometry.gdml> <edep-sim geometry.root>` builds the table from the ROOT geometry, reads the
  GDML with `G4GDMLParser` and prints I and the Sternheimer parameters of both for every material, with the largest
  differences (the numbers of "Agreement with the simulation" above; reading the GDML of the validation samples takes
  a few seconds).
- `tests/framework/043_material_table.json` (module `sand::test::material_table` in `043_modules/`): the table in a
  job, the same object at every event, and a subset of the checks, with the properties of a few materials in the log.

## Files

| File | Content |
|---|---|
| `material_properties.hpp` | `sand::density_effect`, `sand::material_properties`, `sand::material_layer` |
| `material_budget.hpp/.cpp` | `sand::material_budget`, `sand::material_probe`, `sand::fixed_material_budget`, `sand::layer_in_interval()` |
| `material_table.hpp/.cpp` | `sand::material_table` |
