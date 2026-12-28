# magnetic_field

The magnetic field types of sandreco: the interface, `sand::magnetic_field`, and the uniform field,
`sand::uniform_field`. The library `sand_magnetic_field` does not depend on the geometry (no `sand_geoinfo`,
`sand_root_tgeomanager`, `ROOT::Geom` or Geant4), so code that only needs a field, such as a track propagation, can
use it without loading a geometry.

The field of a job is owned by `sand::geoinfo`, which builds it from its `"field_model"` key and gives it
through `field()`: see
[docs/geoinfo.md](../../../../docs/geoinfo.md#magnetic-field).

Units and frame: positions in mm in the global frame of the geometry, fields in tesla, as `sand::pos_3d` and
`sand::dir_3d`.

## Types

| Type | Header | Description |
|---|---|---|
| `sand::magnetic_field` | `magnetic_field/magnetic_field.hpp` | interface of a field, immutable after construction, not copyable |
| `sand::uniform_field` | `magnetic_field/uniform_field.hpp` | the same field everywhere; the only implementation today |

| Member | Description |
|---|---|
| `dir_3d magnetic_field::at(const pos_3d&) const` | B in tesla at a global position in mm |
| `std::string magnetic_field::description() const` | one-line description, e.g. `uniform field (0.6, 0, 0) T` |
| `static std::unique_ptr<const magnetic_field> magnetic_field::create(const ufw::json&)` | build a field from its configuration (below) |
| `uniform_field(const dir_3d&)`, `const dir_3d& uniform_field::value() const` | build a uniform field directly; its value in T |

The uniform field is the same everywhere, also outside the magnet and outside the world. It is meant for the region
inside the magnet, where the tracker and the inner detectors are and the field is uniform to first order. The return
yoke has a different field, which is not described.

## Configuration: `create()`

`magnetic_field::create()` takes the value of the `"field_model"` key of the `sand::geoinfo` configuration: an
object whose `type` key names the kind of field; the other keys depend on the type.

```json
{ "type" : "uniform", "value" : [0.6, 0.0, 0.0] }
```

| Key | Type | Description |
|---|---|---|
| `type` | string, `"uniform"` | required |
| `value` | array of three numbers | required; the field in T, in the global frame |

Any other configuration throws `ufw::exception`, checked in this order: a value that is not an object (a bare array
`[Bx, By, Bz]` included); a missing or non-string `type`, or an unknown one (the message lists the accepted types); a
key other than `type` and `value`, or a missing `value`; a `value` that is not three numbers. Each message gives the
offending value and the expected form.

## CMake

`target_link_libraries(<target> PRIVATE sand_magnetic_field)`. `sand_geoinfo` links it `PUBLIC`, so the users of
`geoinfo` get it already.

## Files

| File | Content |
|---|---|
| `magnetic_field.hpp/.cpp` | `sand::magnetic_field`, with `create()` |
| `uniform_field.hpp/.cpp` | `sand::uniform_field` |

Tests: `tests/standalone/magnetic_field` (the types alone: uniform field, invalid configurations); what concerns
`geoinfo` is in `tests/standalone/geoinfo` and `tests/framework/041_geoinfo_field.json`.
