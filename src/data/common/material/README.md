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

The core of the tracker Kalman filter (`sand_tracker_kalman`, [docs/kalman_filter.md](../../../../docs/kalman_filter.md),
section 2.10) links `sand_material` only, so it loads neither a geometry nor Geant4. The physics of the material
effects (Highland, Bethe-Bloch, the material step) stays in the Kalman library.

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

The Kalman library takes the probe: `propagate(state, z_target, hyp, field_probe, material_probe, config)`,
`daf_fit(...)` and `session::propagate()`, `session::fit()`.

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
| `ionisation_origin origin(const std::string& name) const` | `nist_base` or `composition`, see below; throws if missing |
| `std::size_t size() const`, `std::vector<std::string> names() const` | the materials, in the order of the TGeoManager |
| `static std::string_view to_string(ionisation_origin)` | `"nist_base"`, `"composition"` |
| `static const std::vector<nist_equivalent>& nist_equivalents()` | the table of names below |

**Sources.** The constructor takes the geometry from `sand::root_tgeomanager` and goes through every material of the
TGeoManager. Each quantity comes from the most faithful source, and no physical number is written in the code:

| Quantity | Source |
|---|---|
| density | `TGeoMaterial::GetDensity()`, in the Geant4 internal units of the edep-sim geometries, divided by `CLHEP::g / CLHEP::cm3` |
| X0 | `TGeoMaterial::GetRadLen()`, in mm |
| <Z/A> | sum over the components of the `TGeoMaterial` of w Z / A (mass fraction w, A in g/mol) |
| I and Sternheimer parameters | `G4IonisParamMat` of a `G4Material` with the density of the geometry, built as below |

Density, X0 and <Z/A> are those used by the simulation, computed as in the material description of the tracker
stations of `sand::geoinfo` (merge request 155). The components of the edep-sim `TGeoMixture`s are isotopes
(Graphite has 2, Iron 4, Air 8): they enter <Z/A> as they are, and are summed by Z for Geant4.

**The Geant4 material.**

- Materials with a NIST equivalent: `G4NistManager::BuildMaterialWithNewDensity("sand_material_table/<name>", base,
  density of the geometry)`, with the base of the table below, the only table of the component:

  | Geometry | NIST | | Geometry | NIST |
  |---|---|---|---|---|
  | Graphite | G4_GRAPHITE | | LAr | G4_lAr |
  | C3H6 | G4_POLYPROPYLENE | | GAr | G4_Ar |
  | Mylar | G4_MYLAR | | Air | G4_AIR |
  | Aluminum | G4_Al | | NitrogenGas | G4_N |
  | Copper | G4_Cu | | Scintillator | G4_PLASTIC_SC_VINYLTOLUENE |
  | Gold | G4_Au | | PVT | G4_PLASTIC_SC_VINYLTOLUENE |
  | Iron | G4_Fe | | | |
  | Lead | G4_Pb | | | |
  | Silicon | G4_Si | | | |

  Before using the base, the table checks that the composition is the same: the same elements (Z), and each mass
  fraction within `material_table::s_composition_tolerance` = 0.005. For a hydrocarbon a change w of the hydrogen
  fraction changes the Bragg-rule I by about 1.4 w (relative), so 0.005 keeps the difference below 1%, less than the
  uncertainty of the tabulated values (ICRU Report 37 quotes several percent for compounds), and below 0.1% on dE/dx.
  If the composition differs, the table writes a warning with both compositions and uses the composition. In the SAND
  geometry this happens for Air, whose N2, O2 and Ar fractions by volume are used as mass fractions and which has no
  carbon (N 0.781, O 0.209, Ar 0.009 against N 0.755, O 0.232, Ar 0.013, C 0.0001 of G4_AIR). The scintillators differ
  from G4_PLASTIC_SC_VINYLTOLUENE by at most 0.0013 in the hydrogen fraction and use it;
- other materials, and those that fail the check: a `G4Material` named `sand_material_table/<name>` with the density
  of the geometry, the state of the `TGeoMaterial` (solid, liquid, gas, or undefined, for which Geant4 chooses from
  the density as it does for a GDML material) and one element per Z, the NIST element of natural abundance
  (`G4NistManager::FindOrBuildElement(Z)`) with the sum of the mass fractions of the isotopes. Geant4 computes I with
  the Bragg rule over the elements, and the Sternheimer parameters as below.

The temperature and the pressure are the Geant4 defaults (NTP temperature, STP pressure), those with which Geant4 read
the GDML of the simulation, which gives none. The `TGeoMaterial` values (273.15 K) are the ROOT defaults.

**What Geant4 10.6.3 does with the parameters** (`G4IonisParamMat::ComputeDensityEffectParameters()` and
`SetMeanExcitationEnergy()`, `G4Material` built from a base), which explains the values of the table:

- a single-element material takes the entry of the element in `G4DensityEffectData` (if its state matches), moved by
  corr = ln(rho_nominal(Z) / rho): C-bar + corr, x0 + corr / (2 ln 10), x1 + corr / (2 ln 10). Otherwise a material
  with a base takes the entry of the base, moved by ln(rho_base / rho). Otherwise a material where one element has
  more than 90% of the atoms takes the entry of that element. A correction larger than 1 in absolute value discards
  the entry;
- without an entry, the parameters are computed with the recipe of Sternheimer and Peierls (1971) from I and the
  plasma energy, separately for condensed materials and gases;
- for gases the parameters are moved for the density at STP (a null correction at NTP temperature and STP pressure);
- for insulators (delta0 = 0) a is recomputed, a = (C-bar - 2 ln(10) x0) / (x1 - x0)^k, so that delta is zero at
  x0, as below it;
- a material built from a base gets the I of the base after construction; C-bar, x0 and x1 are then moved by
  2 ln(I_base / I0), with I0 the Bragg-rule value of the construction (a is not recomputed).

So for Graphite (a single element) Geant4 uses the entry of carbon (amorphous, 2.0 g/cm3), not that of G4_GRAPHITE,
moved to 2.23 g/cm3 (corr = -0.1089) and to the I of G4_GRAPHITE, 78 eV, against 81 eV of carbon (-0.0755). For
C3H6 and Mylar it uses the entry of the base, moved to the density of the geometry (C3H6 0.946 against 0.900 g/cm3,
corr = -0.0498; Mylar 1.39 against 1.40, +0.0072), with a recomputed, and moved for the I of the base against the
Bragg value (-0.0006 and +0.0707).

**Comparison with the table of merge request 155**, which had the `G4DensityEffectData` entry of the NIST material
unchanged (the standalone test checks that it is that entry, and the relations above to 1e-12):

| Material | | I [eV] | a | k | x0 | x1 | C-bar | delta0 |
|---|---|---|---|---|---|---|---|---|
| Graphite | table | 78 | 0.2024 | 3.0036 | -0.07513 | 2.44597 | 2.80817 | 0.10 |
| | 155 | 78 | 0.26142 | 2.8697 | -0.0178 | 2.3415 | 2.8680 | 0.12 |
| C3H6 | table | 56.5 | 0.150446 | 3.2855 | 0.142435 | 2.47124 | 3.07470 | 0 |
| | 155 | 56.5 | 0.15045 | 3.2855 | 0.1534 | 2.4822 | 3.1252 | 0 |
| Mylar | table | 78.7 | 0.126782 | 3.3076 | 0.173105 | 2.66760 | 3.40405 | 0 |
| | 155 | 78.7 | 0.12679 | 3.3076 | 0.1562 | 2.6507 | 3.3262 | 0 |

I is the same. The effect on the Bethe-Bloch dE/dx of a muon (the formula of the Kalman library), table against 155:

| p [MeV/c] | 100 | 300 | 1000 | 3000 | 10000 |
|---|---|---|---|---|---|
| Graphite | -0.14% | -0.22% | -0.27% | -0.28% | -0.23% |
| C3H6 | 0.00% | -0.11% | -0.15% | -0.17% | -0.17% |
| Mylar | 0.00% | +0.16% | +0.23% | +0.25% | +0.26% |

For Graphite the difference is mostly the choice of the entry (amorphous carbon instead of graphite), which Geant4
makes for any single-element material built from a base, as for the Graphite of the simulation, which is built from
its composition in the GDML (with I = 81 eV, the element value).

**The vacua.** For gases with C-bar >= 13.804 the Sternheimer-Peierls recipe sets x1 = 5 and x0 = 0.326 C-bar - 2.5,
so x0 >= x1 above C-bar of about 23, that is for air below about 5e-9 g/cm3. In the SAND geometry this is Vac
(1.2e-11 g/cm3, C-bar 29.0, x0 6.95); Vacuum_cryo (1.15e-8 g/cm3) has C-bar 22.1, x0 4.72 < x1 = 5 and keeps its
parameters. With x0 >= x1 the intermediate region is empty and the parameters are outside the range of the recipe:
Geant4 gives delta = 0 for X < x0 and 2 ln(10) X - C-bar above, while the ordering of the PDG formula (X >= x1 first)
would give a negative delta between x1 and x0. The table stores no correction, `density_effect{}`, which is what
Geant4 gives for beta gamma < 10^x0 (about 1e7), and writes it in the log. The energy loss in these materials is
negligible anyway.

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
the same process from the GDML. The prefix also keeps Geant4 from finding them in its tables by name, so the rules
above apply as described. The material registry of Geant4 is global to the process and a name cannot be used twice,
so the table is built only once per process, when the global data is created; a second construction throws. The
Geant4 materials belong to the Geant4 material table, which deletes them at the end of the process.

**Geant4 data files.** Building NIST elements and materials does not need the external data files of Geant4 (the
`G4*DATA` variables): the standalone test passes with all of them removed from the environment.

**Log.** One line per material, with name, density, X0, <Z/A>, I, C-bar and origin (and the NIST base), a warning for
each material that fails the composition check and a line for each material whose density effect is dropped:

```
sand::material_table: Graphite: density 2.23 g/cm3, X0 191.466 mm, Z/A 0.499587 mol/g, I 78 eV, C-bar 2.8082, origin nist_base (G4_GRAPHITE).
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

| Material | Origin | rho [g/cm3] | X0 [mm] | Z/A [mol/g] | I [eV] | C-bar |
|---|---|---|---|---|---|---|
| Vac | composition | 1.225e-11 | 3.0155e13 | 0.499349 | 85.16 | none |
| Rock | composition | 2.82 | 90.14 | 0.495227 | 130.1 | 3.680 |
| Air | composition | 0.001225 | 301550 | 0.499349 | 85.16 | 10.567 |
| Iron | G4_Fe | 7.874 | 17.575 | 0.465613 | 286 | 4.291 |
| Aluminum | G4_Al | 2.7 | 88.93 | 0.481812 | 166 | 4.239 |
| Copper | G4_Cu | 8.96 | 14.356 | 0.456453 | 322 | 4.419 |
| Scintillator | G4_PLASTIC_SC_VINYLTOLUENE | 1.05 | 417.97 | 0.540965 | 64.7 | 3.183 |
| Lead | G4_Pb | 11.342 | 5.616 | 0.395728 | 823 | 6.203 |
| Air35C | composition | 0.00115 | 321216 | 0.499349 | 85.16 | 10.630 |
| Graphite | G4_GRAPHITE | 2.23 | 191.47 | 0.499587 | 78 | 2.808 |
| Mylar | G4_MYLAR | 1.39 | 287.41 | 0.520405 | 78.7 | 3.404 |
| driftGas | composition | 0.00182878 | 114817 | 0.458003 | 166.9 | 11.598 |
| Gold | G4_Au | 19.3 | 3.348 | 0.401082 | 790 | 5.576 |
| C3H6 | G4_POLYPROPYLENE | 0.946 | 473.29 | 0.570380 | 56.5 | 3.075 |
| Carbon_fiber | composition | 1.6 | 266.86 | 0.499587 | 81 | 3.216 |
| Vacuum_cryo | composition | 1.15e-8 | 3.2122e10 | 0.499349 | 85.16 | 22.143 |
| Steel | composition | 7.93 | 17.551 | 0.465982 | 282.4 | 4.258 |
| LAr | G4_lAr | 1.4 | 139.64 | 0.450607 | 188 | 5.212 |
| SteelTMS | composition | 7.85 | 17.663 | 0.465775 | 285.2 | 4.294 |
| LowDensityCarbonSteel | composition | 0.754 | 184.25 | 0.465709 | 284.1 | 6.624 |
| SSteel304 | composition | 7.9 | 17.717 | 0.465944 | 280.3 | 4.247 |
| NitrogenGas | G4_N | 0.0012 | 317931 | 0.499767 | 82 | 10.511 |
| Polyurethane | composition | 0.065 | 6215.6 | 0.532301 | 70.9 | 6.165 |
| G10 | composition | 1.85 | 140.83 | 0.500491 | 119.3 | 3.920 |
| FR4 | composition | 1.85 | 140.83 | 0.500491 | 119.3 | 3.920 |
| Silicon | G4_Si | 2.33 | 93.66 | 0.498575 | 173 | 4.435 |
| EJ280WLS | composition | 1.023 | 429.18 | 0.541600 | 64.68 | 3.208 |
| PSA | composition | 1.18 | 338.43 | 0.534356 | 70.96 | 3.264 |
| PVT | G4_PLASTIC_SC_VINYLTOLUENE | 1.023 | 429.18 | 0.541600 | 64.7 | 3.209 |
| GAr | G4_Ar | 0.001784 | 109579 | 0.450607 | 188 | 11.877 |

## Plans

- A `material_budget` from the layers of the stations of `tracker_info` (merge request 158), with the properties of
  `sand::material_table`, held by the Kalman engine, with its probe in the session.
- A `material_budget` that walks the ROOT geometry, with its navigator in the lookup state of the probe.
- The table could take keys later (for example other NIST equivalents); today it has none.

## CMake

`target_link_libraries(<target> PRIVATE sand_material)` for the types, `sand_material_table` for the table (it brings
the types). The Kalman core links `sand_material` `PUBLIC`.

## Tests

- `tests/standalone/material/material_types.test.cpp` (links only `sand_material`): the interval of the layers along
  and against the motion and on the planes (the cases moved from the Kalman test), the fixed budget ignoring x, y and
  the slopes, unbound and moved probes, and a budget with lookup state (a counter) showing that two probes of the same
  const budget have separate states and that a moved probe carries its state.
- `tests/standalone/material/material_table.test.cpp`: the table built in a ufw context with the geometry of the
  image. All the materials of the TGeoManager, in order; density, X0 and Z/A equal, bit for bit, to the computation of
  merge request 155; I and the Sternheimer parameters equal to those of the Geant4 materials, except for Vac; for
  Graphite, C3H6 and Mylar the origin, the density (2.23 g/cm3 for Graphite, within the 1e-7 of the unit difference
  above), I equal to that of 155, the 155 parameters equal to the `G4DensityEffectData` entry, and the table
  parameters equal to the Geant4 rules above recomputed in the test (tolerance 1e-12, the rounding of G4Log and
  G4Exp against std::log and std::exp); driftGas and SSteel304 from their composition, with I from the Bragg rule
  and between the I of their elements; the composition check for every name of the NIST table (Air rejected, the
  scintillators accepted); the vacua; `at()` of a missing name; a configuration with a key; a second construction.
- `tests/framework/043_material_table.json` (module `sand::test::material_table` in `043_modules/`): the table in a
  job, the same object at every event, and a subset of the checks, with the properties of a few materials in the log.

## Files

| File | Content |
|---|---|
| `material_properties.hpp` | `sand::density_effect`, `sand::material_properties`, `sand::material_layer` |
| `material_budget.hpp/.cpp` | `sand::material_budget`, `sand::material_probe`, `sand::fixed_material_budget`, `sand::layer_in_interval()` |
| `material_table.hpp/.cpp` | `sand::material_table` |
