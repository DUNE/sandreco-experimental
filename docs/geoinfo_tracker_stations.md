# Tracker stations: IDs, order along z, views and wire places

`sand::geoinfo::tracker_info` (`geoinfo/tracker_info.hpp`) describes the tracker as a list of stations, each with its
wires. Besides the stations in the order of the geometry, it gives three geometric facts that are the same for every
user: the stations ordered along z, the views of each station and the place of each wire. They are built once, when
the tracker is built (`geoinfo::tracker()`), and do not change afterwards. They work for every tracker:
`drift_info`, `generic_drift_info` and `stt_info`.

## Station ID: the index in `stations()`

`stations()` lists the stations in the order of the geometry. The index of a station in this list is its station ID:

- the supermodule of the `geo_id` of its wires (`geo_id::drift.supermodule`, `geo_id::stt.supermodule`);
- the link of the DAQ channels of its wires, `station::daq_link`.

`get_station_by_ID(i)` returns `stations()[i]` and throws `std::out_of_range` if there is no such station. The drift
digitizations (`drift_fast_digi`, `drift_fast_generic_digi`) look up the station of a hit with
`get_station_by_ID(geo_id.drift.supermodule)`, and `path(geo_id)` of the three trackers uses the same index. This is
why the order of `stations()` is not changed: it is not the order along z.

The trackers do not enforce the convention: it holds because the geometry lists the stations in the order of their
supermodule number. The geoinfo framework tests (021, 034, 035) check it on the test geometries: for every index `i`,
`daq_link`, the link of every wire channel and `get_station_by_ID(i)` agree, and the station of each ID has the z,
target and number of wires of the main branch before these additions.

## Stations along z

`stations_along_z()` returns the same stations ordered by `station::z()`, upstream first. `station::z()` is the z of
the corners of the station, which the three trackers set to the centre of the station box along z. Stations with the
same z keep the order of `stations()`, that is of their ID. `index_along_z(station)` gives the index of a station in
this list; it throws `std::out_of_range` for a station that is not of this tracker.

In the drift geometry the order along z is not the order of the IDs: the first station along z is the tracker-only
station, ID 40, followed by IDs 30-39, 51-60, 71-80, 61-70, 41-50, 20-29, 10-19 and 0-9. In the generic drift and STT
test geometries the two orders are the same.

## Views

A view of a station is the group of its wires that have the same direction. `views(station)` returns them as
`tracker_info::view`, each with:

| Member | Content |
|---|---|
| `angle` | direction of the wires [rad], in [-pi/2, pi/2): that of the first wire of the view |
| `wires` | the wires of the view, in the order of `station::wires` |

The direction of a wire is the angle atan2(dy, dx) of `wire::direction()`, folded into [-pi/2, pi/2), so that a wire
and a wire antiparallel to it have the same direction. Two wires are in the same view if their directions differ by
less than `tracker_info::s_view_angle_tolerance` = 1e-6 rad, modulo pi. This tolerance absorbs the rounding of the
coordinates of the wire ends: it is not a physical tolerance on the alignment of the wires. The views are ordered by
angle, and every wire of the station is in exactly one view. `views()` throws `std::out_of_range` for a station that
is not of this tracker.

The views are a geometric grouping, not the planes of the geometry:

- two planes with parallel wires are one view;
- the index of a view is not the plane number of the geometry. In `drift_info` the planes are X = 0 (0 degrees),
  U = 1 (-5 degrees), V = 2 (+5 degrees); ordered by angle, the views are U, X, V;
- the index of a view is local to its station: a station with fewer directions has fewer views.

What the test geometries give:

| Geometry | Stations | Views per station | View angles |
|---|---|---|---|
| drift, v2026.03.06 (034) | 81 | 3; 2 for the tracker-only station, ID 40, which has no V plane | -5, 0, +5 degrees |
| generic drift (021), planes at 0, -5, +5, 0 degrees | 50 | 3: the planes 0 and 3 are one view | -5, 0, +5 degrees |
| STT (035) | 79 | 2: the two X planes of the tracker-only modules are one view | -90, 0 degrees |

In the generic drift the view angles come from the `view_angle` configuration, so a configuration with other angles
gives other views. In the STT the vertical straws have direction -90 degrees, the horizontal ones 0.

## Place of a wire

`place(wire)` returns the `tracker_info::wire_place` of a wire:

| Member | Content |
|---|---|
| `station_index` | index of the station of the wire in `stations_along_z()` |
| `view_index` | index of the view of the wire in `views()` of its station |
| `wire_index` | identifier of the wire: its running index, 0 to `wire_count() - 1` |

The identifier counts the wires of the stations along z and, inside a station, in the order of `station::wires` (the
order in which the tracker builds them from the geometry). It is stable: the same geometry and configuration give the
same identifier. The place is looked up in a table built with the tracker; `place()` throws `std::out_of_range` for a
wire that is not of this tracker. `wire_count()` is the number of wires of the tracker.

For example, in the drift geometry, the wire of DAQ link 0, channel 0x10000 (station ID 0, plane U, first wire) is at
`{station_index 71, view_index 0, wire_index 37138}`: station ID 0 is the 72nd along z, its wires start after the
37075 wires of the stations upstream of it, and its X plane (63 wires) comes before the U plane in `station::wires`.

## Example

```cpp
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

const auto& tracker = instance<sand::geoinfo>().tracker();
for (const auto* station : tracker.stations_along_z()) {
  for (const auto& view : tracker.views(*station)) {
    // view.angle, view.wires
  }
}
const auto& place = tracker.place(tracker.wire_at(digit.channel()));
```

## Tests

- `tests/standalone/geoinfo/tracker_stations`: the rules on stations and wires built by hand: equal z keep the order
  of the IDs; antiparallel and vertical wires; directions closer than the tolerance in one view, farther in two; the
  order of the identifiers; `std::out_of_range` for a station or a wire of another tracker.
- `tests/framework/021_geoinfo_generic_drift.json`, `034_geoinfo_tracker_drift.json`, `035_geoinfo_tracker_stt.json`
  (module in `tests/framework/030_modules`): on each geometry, the station ID convention and the station of each ID;
  the stations strictly ordered along z, by `station::z()`, by their material layers and by their wires; the views
  (angles per station, each wire in one view within the tolerance); the identifiers counted along z; the places of a
  few wires given by DAQ channel, derived by counting the wires of the planes.
