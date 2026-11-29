# Geometry information (`sand::geoinfo`)

`sand::geoinfo` (library `sand_geoinfo`, `src/data/common/geoinfo`) is the global complex data that describes the
SAND geometry loaded by `sand::root_tgeomanager`: the subdetector descriptions (`ecal()`, `grain()`, `tracker()`),
`get_info()` for the subdetector at a point, and the magnetic field. It is configured in the `globals` section of a
job:

```json
"globals" : {
  "sand::root_tgeomanager" : { "geometry" : "test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root" },
  "sand::geoinfo" : { "field" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] } }
}
```

Units: lengths in mm in the global frame of the loaded geometry, as written by edep-sim.

## Magnetic field

### Interface

Declared in `geoinfo/geoinfo.hpp`, with the field classes in `geoinfo/field_info.hpp`:

| Member                                   | Description                                                                  |
|------------------------------------------|------------------------------------------------------------------------------|
| `dir_3d field_at(const pos_3d&) const`   | B in tesla at a global position in mm                                        |
| `field_probe make_field_probe() const`   | a new probe, the lookup object to be kept by the caller (see below)          |
| `bool has_field() const`                 | whether a field is configured                                                |
| `const field_info& field() const`        | the field description, today always a `uniform_field`                        |

`field_at`, `make_field_probe` and `field` throw `geoinfo::field_not_configured` when the configuration has no
`"field"` key; the message says how to add one.

```cpp
#include <geoinfo/field_info.hpp>

auto const& gi = instance<sand::geoinfo>();
sand::dir_3d b = gi.field_at(sand::pos_3d(0., -2384.73, 23910.)); // (0.6, 0, 0) T in the tracker

// in a process, keep a probe as a member and bind it once
sand::geoinfo::field_probe m_probe;
...
if (!m_probe) {
  m_probe = gi.make_field_probe();
}
sand::dir_3d b = m_probe.field_at(p);
```

### Configuration

The `"field"` key of the `sand::geoinfo` configuration is an object whose `type` key names the kind of field; the
other keys depend on the type. The only type today is `"uniform"` (`geoinfo::uniform_field`):

```json
"field" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
```

| Key     | Type                   | Description                                   |
|---------|------------------------|-----------------------------------------------|
| `type`  | string, `"uniform"`    | required                                      |
| `value` | array of three numbers | required; the field in T, in the global frame |

The field is the same everywhere, also outside the magnet and outside the world. It is meant for the region inside
the magnet, where the tracker and the inner detectors are and the field is uniform to first order. The return yoke
has a different field, which is not described.

Without the key there is no field, and jobs that do not ask for it behave as before. Any other configuration is an
error, checked in this order: a `"field"` that is not an object (a bare array `[Bx, By, Bz]` included); a missing or
non-string `type`, or an unknown one (the message lists the accepted types); a key other than `type` and `value`, or
a missing `value`; a `value` that is not three numbers. Each message gives the offending value and the expected
form. The field is built when `geoinfo` is constructed, so these errors are reported when the job starts.

### Probes and threads

`geoinfo` is a single object shared by all modules, so it keeps no lookup state. A caller doing repeated lookups,
for instance along a propagation, keeps a `geoinfo::field_probe` and reuses it. For the uniform field a probe returns
the value; a future implementation of `field_info` can keep its lookup state in the probe (a navigator, a cache)
without changing the interface.

Threads: keep one probe per caller and per thread, and do not use a probe from several threads at once. This is the
rule even if a probe has no state today. The field description is immutable after construction.

Lifetime: a probe refers to the field of the `geoinfo` that made it and must not outlive it. It is movable, not
copyable; a default-constructed or moved-from probe is unbound: `field_at` throws and `operator bool` returns false.

### Tests

- `tests/standalone/geoinfo/geoinfo_field`: uniform field (value, description, the same value at points in SAND,
  outside it and outside the world, from `field_at` and a probe); missing `"field"` key; invalid configurations (not
  an object, bad or unknown `type`, missing or extra keys, bad `value`), with the messages they give;
  probe against `field_at` on random points and lines; moved and unbound probes.
- `tests/framework/041_geoinfo_field.json`: a job with a uniform field, checking points in the tracker, in the
  calorimeter and outside the world with `field_at` and with a probe kept across events.

The standalone test loads the geometry from the sandreco data of the image, given by the CMake cache variable
`SANDRECO_IMAGE_DATA_DIR` (default `/usr/local/share/sandreco/data`) and passed to every standalone test as
`SAND_IMAGE_DATA_DIR`; it does not depend on `CMAKE_INSTALL_PREFIX`.

A position-dependent field, for example a measured map, can be added as another implementation of `field_info`; the
modules that use `field_probe` will not change.
