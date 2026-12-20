# Geometry information (`sand::geoinfo`)

`sand::geoinfo` (library `sand_geoinfo`, `src/data/common/geoinfo`) is the global complex data that describes the
SAND geometry loaded by `sand::root_tgeomanager`: the subdetector descriptions (`ecal()`, `grain()`, `tracker()`),
`get_info()` for the subdetector at a point, and the magnetic field. It is configured in the `globals` section of a
job:

```json
"globals" : {
  "sand::root_tgeomanager" : { "geometry" : "test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root" },
  "sand::geoinfo" : { "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] } }
}
```

Units: lengths in mm in the global frame of the loaded geometry, as written by edep-sim.

## Tracker

`tracker()` describes the tracker stations and their wires (`geoinfo/tracker_info.hpp`):

- [Tracker stations: IDs, order along z, views, planes and wire places](geoinfo_tracker_stations.md): the
  station IDs and `get_station_by_ID()`, `get_station_by_z_order()`, `views()`, `planes()` and `place()`;
- [Material description of the tracker stations](geoinfo_tracker_materials.md): the material layers of each station.

## Magnetic field

`geoinfo` owns the magnetic field of the job, built from its `"field_model"` key. The field types
(`sand::magnetic_field`, `sand::uniform_field`, `sand::field_probe`) are in their own library, `sand_magnetic_field`,
which does not depend on the geometry: they, the probes and their thread and lifetime rules are described in
[its README](../src/data/common/magnetic_field/README.md).

### Interface

Declared in `geoinfo/geoinfo.hpp`, which includes `magnetic_field/magnetic_field.hpp`:

| Member                                   | Description                                                                  |
|------------------------------------------|------------------------------------------------------------------------------|
| `dir_3d field_at(const pos_3d&) const`   | B in tesla at a global position in mm                                        |
| `field_probe make_field_probe() const`   | a new probe, the lookup object to be kept by the caller                      |
| `bool has_field() const`                 | whether a field is configured                                                |
| `const magnetic_field& field() const`    | the field description, today always a `uniform_field`                        |

`field_at`, `make_field_probe` and `field` throw `geoinfo::field_not_configured` when the configuration has no
`"field_model"` key; the message says how to add one.

```cpp
#include <geoinfo/geoinfo.hpp>

auto const& gi = instance<sand::geoinfo>();
sand::dir_3d b = gi.field_at(sand::pos_3d(0., -2384.73, 23910.)); // (0.6, 0, 0) T in the tracker
```

A caller doing repeated lookups keeps a `sand::field_probe` from `make_field_probe()`, one per caller and per thread
(see the README of `magnetic_field`).

### Configuration

The `"field_model"` key of the `sand::geoinfo` configuration is an object whose `type` key names the kind of field;
the other keys depend on the type. The only type today is `"uniform"` (`sand::uniform_field`):

```json
"field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
```

| Key     | Type                   | Description                                   |
|---------|------------------------|-----------------------------------------------|
| `type`  | string, `"uniform"`    | required                                      |
| `value` | array of three numbers | required; the field in T, in the global frame |

The field is the same everywhere, also outside the magnet and outside the world. It is meant for the region inside
the magnet, where the tracker and the inner detectors are and the field is uniform to first order. The return yoke
has a different field, which is not described.

Without the key there is no field, and jobs that do not ask for it behave as before. Any other configuration is an
error (the checks and their order are listed in the README of `magnetic_field`, under `create()`). The field is built
when `geoinfo` is constructed, so these errors are reported when the job starts.

The key was called `"field"` before it was renamed `"field_model"`. A configuration that still uses `"field"` is
rejected when `geoinfo` is constructed, with an unknown-key error that names `"field_model"`; it is neither accepted
as an alias nor ignored. This applies to `"field"` only: `geoinfo` does not check its other keys.

### Tests

- `tests/standalone/geoinfo/geoinfo_field`: the `"field_model"` key reaches the field (value, description, the same
  value at points in SAND, outside it and outside the world, from `field_at` and a probe); missing `"field_model"`
  key; an invalid `"field_model"` stops the construction; the former key `"field"` is rejected, alone and next to a
  valid `"field_model"`; probe against `field_at` on random points and lines.
- `tests/standalone/magnetic_field/magnetic_field`: the field types without the geometry (see the README of
  `magnetic_field`).
- `tests/framework/041_geoinfo_field.json`: a job with a uniform field, checking points in the tracker, in the
  calorimeter and outside the world with `field_at` and with a probe kept across events.

The `geoinfo` standalone test loads the geometry from the sandreco data of the image, given by the CMake cache
variable `SANDRECO_IMAGE_DATA_DIR` (default `/usr/local/share/sandreco/data`) and passed to every standalone test as
`SAND_IMAGE_DATA_DIR`; it does not depend on `CMAKE_INSTALL_PREFIX`.
