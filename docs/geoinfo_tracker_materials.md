# Material description of the tracker stations

`sand::geoinfo::tracker_info` describes, for every tracker station, the material that a track crosses going along z:
the target, the chamber walls, the gas, and whatever else the geometry puts inside the station. The description is
geometric: where each slab of material is, how thick it is and what it is made of, by name. It is one of the inputs
for the material effects in track fitting (multiple scattering, energy loss); geoinfo does not depend on any fitting
code.

The physical properties of the materials (density, <Z/A>, mean excitation energy, density effect) are not part of
geoinfo. They come from `sand::material_table`, asked by the name of the material, where they are needed: see
[src/data/common/material/README.md](../src/data/common/material/README.md). This way there is one source for the
mean excitation energy and the density effect parameters (those of the simulation), and geoinfo does not depend on
`sand_material_table` and its Geant4 materials library.

## Data

Each `tracker_info::station` has `layers`, a `std::vector<tracker_info::material_layer>` ordered by z, with no
overlaps. A layer has:

| Member | Unit | Content |
|---|---|---|
| `z_min`, `z_max` | mm | upstream and downstream faces, global z |
| `material` | | name of the material in the ROOT geometry, the key of `sand::material_table::at()` |
| `radiation_length` | mm | X0 of the material, `TGeoMaterial::GetRadLen()` as it is |

`thickness()` and `x_over_x0()` give the layer thickness in mm and in units of X0; `station::radiation_lengths()` is the
sum of x/X0 over the station. They are diagnostics of the geometry, which is why the layer keeps X0: it is the same
value that `sand::material_table` gives for that material, because both read it from the same `TGeoMaterial`.

Every `material` is the name of a material of the geometry, so `sand::material_table::at()` finds it in a job on the
same geometry (the framework test 030 checks it against `root_tgeomanager::materials()`). In the test geometries the
layers are made of:

| Geometry | Materials of the layers |
|---|---|
| drift chambers (034) | `C3H6`, `Graphite`, `Mylar`, `driftGas` |
| STT (035) | `Air35C`, `C3H6`, `Graphite`, `Mylar`, `stGas_Ar19`, `stGas_Xe19` |

The station also keeps `target_box` (full size of the target along global x, y, z, in mm, all positive) and
`target_density` (g/cm3), used for `tracker_info::target_masses()`, which returns kg.

## How the layers are built

While each station is built (`drift_info`, `generic_drift_info`, `stt_info`), `tracker_info::sample_material_layers`
takes a navigator from `root_tgeomanager`, places it on the upstream face of the station box at one point (x, y), and
steps along +z with `FindNextBoundaryAndStep` up to the downstream face:

- each step in a volume whose path is inside the station gives a layer, with the name and X0 of the material of that
  volume; consecutive steps in the same volume are merged, while different volumes stay separate layers even when
  they are made of the same material (an STT target and the first radiator foil are both C3H6);
- steps in volumes of other stations (the station boxes overlap by a fraction of a micron) and steps shorter than
  1 pm are dropped.

The method does not depend on volume names, so it works for any chamber layout.

The sampling point is:

- for the drift chambers (`drift_info`, `generic_drift_info`), the centre (x, y) of the station; the drift planes
  are uniform in x and y, so any point gives the same layers;
- for the STT, a point halfway between two adjacent wires in each view (x between vertical wires, y between
  horizontal wires, taking the wires of all planes of the view so that staggered layers are included), at the gap
  closest to the station centre. Each straw has its wire on the axis, and the centre of the station can be on a
  straw axis: the line would then cross a wire head-on (40 um of gold, 0.012 X0, as much as a graphite target),
  which a track does only rarely. Between two wires the line crosses straw walls and gas only.

For example, a graphite station of the drift geometry (034) has 8 layers and 0.02143 X0 in total:

| z [mm] | Thickness [mm] | Material | X0 [mm] | x/X0 |
|---|---|---|---|---|
| 25440.20 - 25444.20 | 4.00 | `Graphite` | 191.5 | 2.089e-02 |
| 25444.20 - 25444.22 | 0.02 | `Mylar` | 287.4 | 6.959e-05 |
| 25444.22 - 25454.22 | 10.00 | `driftGas` | 114816.8 | 8.710e-05 |
| ... | | | | |
| 25474.26 - 25474.28 | 0.02 | `Mylar` | 287.4 | 6.959e-05 |

(three gas gaps, each between two Mylar foils).

## Density of the target

The edep-sim geometries used by sandreco store lengths (and X0) in mm and densities in Geant4 internal units, where
1 g/cm3 = `CLHEP::g / CLHEP::cm3` (about 6.24150907e18). `tracker_info` converts the density of the target material
to g/cm3 with that constant, from the CLHEP headers only (no Geant4 library). The files are written by another Geant4,
whose CLHEP has another value of the electron charge: the conversion leaves a relative difference of 9.2e-8, far below
the uncertainty of any density, described in "Densities of the files and CLHEP" in
[src/data/common/material/README.md](../src/data/common/material/README.md). `sand::material_table` uses the same
conversion, so the two densities agree.

For example, the graphite of the targets has `GetDensity()` = 1.392e19, that is 2.23 g/cm3, and X0 = 191.5 mm,
i.e. rho X0 = 42.70 g/cm2, the value of the Geant4 G4_GRAPHITE material. A target density outside 0.1-30 g/cm3 after
the conversion stops the construction, since it means the geometry is in other units.

## Limitations

- The layers describe the material along one line. This is exact for the drift chambers, whose planes are uniform in
  x and y, but not for the STT: there the line crosses one particular sequence of straw walls and gas (between the
  wires, see above), not an average over the straw plane. An averaged description of the straw planes is a follow-up.
- In the drift geometry of 2026 (`sand_drift1_v2026.03.06`) the drift planes have gold field and sense wires (radius
  0.1 and 0.04 mm, one of each per 20.28 mm cell). The line at the centre of the station crosses none, so the layers
  have no wires; averaged over a plane they are 1.797 um of gold, 5.4e-4 X0, 0.0016 X0 per station. See "Material scan
  and Highland per layer" in [docs/kalman/validation.md](kalman/validation.md#material-scan-and-highland-per-layer).
- The STT C3H6 stations contain a transition radiator of about 100 C3H6 foils with air gaps: each foil and each gap is a
  layer (about 230 layers per station).
- The layers carry no physical property but X0: a user of the layers that needs the energy loss asks
  `sand::material_table` for each material name.
