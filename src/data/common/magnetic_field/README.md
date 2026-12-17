# magnetic_field

The magnetic field types of sandreco: a field description, `sand::magnetic_field`, and a lookup object kept by the
caller, `sand::field_probe`. The library `sand_magnetic_field` does not depend on the geometry (no `sand_geoinfo`,
`sand_root_tgeomanager`, `ROOT::Geom` or Geant4), so code that only needs a field, such as a track propagation, can
use it without loading a geometry.

The field of a job is owned by `sand::geoinfo`, which builds it from its `"field_model"` key and gives it
through `field()`, `field_at()` and `make_field_probe()`: see
[docs/geoinfo.md](../../../../docs/geoinfo.md#magnetic-field).

Units and frame: positions in mm in the global frame of the geometry, fields in tesla, as `sand::pos_3d` and
`sand::dir_3d`.

## Types

Declared in `magnetic_field/magnetic_field.hpp`:

| Type | Description |
|---|---|
| `sand::magnetic_field` | abstract field description, immutable after construction, not copyable |
| `sand::uniform_field` | the same field everywhere; the only implementation today |
| `sand::field_probe` | lookup object for one caller, bound to a `magnetic_field` |

| Member | Description |
|---|---|
| `dir_3d magnetic_field::at(const pos_3d&) const` | B in tesla at a global position in mm |
| `std::string magnetic_field::description() const` | one-line description, e.g. `uniform field (0.6, 0, 0) T` |
| `static std::unique_ptr<const magnetic_field> magnetic_field::create(const ufw::json&)` | build a field from its configuration (below) |
| `uniform_field(const dir_3d&)`, `const dir_3d& uniform_field::value() const` | build a uniform field directly; its value in T |
| `field_probe()`, `explicit field_probe(const magnetic_field&)` | an unbound probe; a probe bound to a field |
| `dir_3d field_probe::field_at(const pos_3d&)` | B in tesla at a global position in mm; throws if unbound |
| `explicit field_probe::operator bool() const` | whether the probe is bound |

The uniform field is the same everywhere, also outside the magnet and outside the world. It is meant for the region
inside the magnet, where the tracker and the inner detectors are and the field is uniform to first order. The return
yoke has a different field, which is not described.

A position-dependent field, for example a measured map, can be added as another implementation of
`magnetic_field`; the code that uses `field_probe` will not change.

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

## Probes

The object that owns the field (`sand::geoinfo`) is shared by all modules, so it keeps no lookup state. A caller
doing repeated lookups, for instance along a propagation, keeps a `field_probe` and reuses it. For the uniform field
a probe returns the value; a future implementation of `magnetic_field` can keep its lookup state in the probe (a
navigator, a cache) without changing the interface.

In a process, with the field of `sand::geoinfo`:

```cpp
#include <geoinfo/geoinfo.hpp>
#include <magnetic_field/magnetic_field.hpp>

// a member of the process, unbound until the first event
sand::field_probe m_probe;
...
if (!m_probe) {
  m_probe = instance<sand::geoinfo>().make_field_probe();
}
sand::dir_3d b = m_probe.field_at(p);
```

Without `geoinfo`, a probe can be bound to any field: `sand::field_probe probe(field);`.

### Threads and lifetime

Threads: keep one probe per caller and per thread, and do not use a probe from several threads at once. This is the
rule even if a probe has no state today. The field description is immutable after construction.

Lifetime: a probe refers to the field it is bound to and must not outlive the object that owns the field (for the
field of a job, the `geoinfo`). It is movable, not copyable; a default-constructed or moved-from probe is unbound:
`field_at` throws and `operator bool` returns false.

## CMake

`target_link_libraries(<target> PRIVATE sand_magnetic_field)`. `sand_geoinfo` links it `PUBLIC`, so the users of
`geoinfo` get it already.

## Files

| File | Content |
|---|---|
| `magnetic_field.hpp/.cpp` | `sand::magnetic_field`, `sand::uniform_field`, `sand::field_probe` |

Tests: `tests/standalone/magnetic_field` (the types alone: uniform field, invalid configurations, moved and unbound
probes); what concerns `geoinfo` is in `tests/standalone/geoinfo` and `tests/framework/041_geoinfo_field.json`.
