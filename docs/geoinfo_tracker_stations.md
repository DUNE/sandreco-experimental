# Tracker stations: IDs, cells, order along z, views, planes and wire places

`sand::geoinfo::tracker_info` (`geoinfo/tracker_info.hpp`) describes the tracker as a list of stations, each with its
cells, which own the wires. Besides the stations in the order of the geometry, it gives four geometric facts that are
the same for every user: the stations ordered along z, the views and the planes of each station, and the place of each
wire. They are built once, when the tracker is built (`geoinfo::tracker()`), and do not change afterwards. They work for
every tracker: `drift_info`, `generic_drift_info` and `stt_info`.

## Station ID

`stations()` lists the stations in the order of the geometry. The position of a station in this list,
`station::index`, is not its ID: a station is found by its ID with `get_station_by_ID(id)`.

The ID of a station is the supermodule of the `geo_id` of its wires (`geo_id::drift.supermodule`,
`geo_id::stt.supermodule`), computed by `id(path)` of the tracker while the station is built and stored in
`station::supermodule`. When the tracker is built, `tracker_info` makes a table from the ID to the station;
`get_station_by_ID()` and `path(geo_id)` of the three trackers look the station up in it. The drift
digitizations (`drift_fast_digi`, `drift_fast_generic_digi`) find the station of a hit with
`get_station_by_ID(geo_id.drift.supermodule)`.

- An ID of no station throws `std::out_of_range`.
- Two stations with the same ID are a geometry error: building the tracker throws `std::runtime_error`, naming the ID
  and the two stations (position in `stations()` and z).

The ID is not the DAQ link. `station::daq_link` is the link of the DAQ channels of the wires of the station, and several
stations can share one. The three trackers set it to the supermodule, but no code may rely on that: to find a station
use its ID, to find a wire use `wire_at(channel)`. Every wire must have its own DAQ channel (link and channel number
together): two wires with the same one are a geometry error, and building the tracker throws `std::runtime_error`,
naming both wires and their stations.

In the test geometries the IDs happen to be 0 to N-1 in the order of `stations()`; the code does not rely on it.

## Cells

A station owns its cells, `station::cells`, sorted top down and north to south; a cell owns its wire, `sense_wire()`.
`cell_at(channel)` gives the cell of a DAQ channel and `wire_at(channel)` its wire; both search the stations and raise
an error for a channel of no wire. The views, the planes and `select()` give wires.

The shape of a cell is its class (`geoinfo/cell.hpp`). Along the wire it has no end.

| Class | Dimensions | From |
|---|---|---|
| `rectangular_cell`, the drift chambers | `half_width()`, across the wire | half of the `view_spacing` of the view |
| | `half_depth()`, along z | the gas volume of the view in the geometry |
| `circular_cell`, the straw tubes | `radius()` | the outer radius of the tube in the geometry |

`part_inside(position, direction)` gives the part of a line inside the cell, as the two parameters `first` and `last`
of the points `position + parameter * direction`. If the line misses the cell it gives the point of the line nearest to
the cell, with `first` equal to `last`, so the answer is never empty. For a rectangular cell it is the point nearest to
one of the corners; if the line is parallel to a side two corners are equally near, and it can be either. A line
parallel to the wire is an error.

For a cell of 10 x 10 mm and the line y = 6 - 0.3 z, with the wire in the origin, the part inside goes from z = 3.33 mm
to z = 5 mm. Its point nearest to the wire is 6.01 mm away, while the nearest point of the whole line, outside the
cell, is at 5.75 mm.

What the test geometries give [mm]:

| Geometry | Cell | From the configuration |
|---|---|---|
| drift, v2026.03.06 (034) | half width 10, half depth 5 | `view_spacing` 20, `distance_between_views` 10 |
| generic drift (021) | half width 5, half depth 5.99 | `view_spacing` 10, `distance_between_views` 12 |
| STT (035) | radius 2.5 | |

`wire::max_radius` of the drift chambers comes from `view_spacing` and `distance_between_views`, not from the cell: in
the generic drift geometry the gas is 0.02 mm thinner than that distance. The gas of a straw ends at 2.48793 mm, inside
the wall of the tube.

In the generic drift geometry 1082 of the 66754 wires, 3 to 7 at the ends of each plane, are in the frame of the
station, outside the gas: the wires are placed in the box of the station, which includes the frame.

## Stations along z

`get_station_by_z_order(k)` returns the station at position `k` along z: 0 is the most upstream, `stations().size() - 1`
the most downstream; a larger `k` throws `std::out_of_range`. The stations are ordered by `station::z()`, the z of the
corners of the station, which the three trackers set to the centre of the station box along z. Stations with the same z
keep the order of `stations()`. `index_along_z(station)` is the inverse, the position of a station along z; it throws
`std::out_of_range` for a station that is not of this tracker.

In the drift geometry the order along z is not the order of the IDs: the first station along z is the tracker-only
station, ID 40, followed by IDs 30-39, 51-60, 71-80, 61-70, 41-50, 20-29, 10-19 and 0-9. In the generic drift and STT
test geometries the two orders are the same.

## Views

A view of a station is the group of its wires that have the same direction. `views(station)` returns them as
`tracker_info::view`, each with:

| Member | Content |
|---|---|
| `angle` | direction of the wires [rad], in [-pi/2, pi/2): that of the first wire of the view |
| `wires` | the wires of the view, in the order of `station::cells` |

The direction of a wire is the angle atan2(dy, dx) of `wire::direction()`, folded into [-pi/2, pi/2). Two wires are in the same view if their directions differ by
less than `tracker_info::s_view_angle_tolerance` = 1e-6 rad, modulo pi. This tolerance absorbs the rounding of the
coordinates of the wire ends: it is not a physical tolerance on the alignment of the wires. The views are ordered by
angle, and every wire of the station is in exactly one view. `views()` throws `std::out_of_range` for a station that
is not of this tracker.

All the wires of a view have the same orientation from head (the readout end) to tail. Two antiparallel wires would be
in the same view, so they are a geometry error: building the tracker throws `std::runtime_error`, naming the station
and the wire. In `drift_info` and `generic_drift_info` the head is the end with the smaller x. For a `view_angle` of
exactly +90 degrees the two ends have the same x up to rounding, the heads of the wires end up on both sides and the
configuration is rejected; -90 degrees describes the same wires and is accepted.

The views are a geometric grouping, not the planes of the station ([Planes](#planes)):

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

## Planes

A plane of a station is the group of its wires that are at the same z. `planes(station)` returns them as
`tracker_info::plane`, ordered by z, upstream first:

| Member | Content |
|---|---|
| `z` | global z of the plane [mm]: the smallest z of its wires |
| `wires` | the wires of the plane, in the order of `station::cells` |
| `station_index` | index along z of the station of the plane, `index_along_z()` |
| `along_z` | position of the plane along z in the whole tracker, 0 to `plane_count() - 1` (below) |

Every wire of the station is in exactly one plane. `planes()` throws `std::out_of_range` for a station that is not of
this tracker.

One tolerance, `tracker_info::s_plane_z_tolerance` = 1e-6 mm, defines the planes. When the tracker is built:

1. the two ends of every wire must be at the same z within the tolerance; the z of the wire is that of its midpoint. Its
   ends must differ in x or y: a wire without length has no direction;
2. the wires of the station are taken in order of z. A wire within the tolerance of the first wire of the current
   plane is in that plane, otherwise it starts the next one: a plane is never wider than the tolerance;
3. consecutive planes must be separated by more than the tolerance, from the last wire of one to the first wire of the
   next. With wires at 0, 0.8 and 1.6 tolerances, the third is not in the plane of the first, but it is not separated
   from the second;
4. all the wires of a plane must be in the same view. A view can have several planes;
5. the planes of a station must all be upstream of those of the next station along z, separated by more than the
   tolerance, from the last wire of one station to the first plane of the other. Stations without wires are skipped.

A geometry that breaks rule 1, 3, 4 or 5 is an error: building the tracker throws `std::runtime_error`, naming the
station and the wire (rules 1 and 3) or the plane (rule 4), or the two stations (rule 5). So a user of the planes can
rely on every wire lying in one plane perpendicular to z, parallel to the other wires of the plane, and on the planes of
the stations, taken along z, being in order of z over the whole tracker.

The tolerance absorbs the rounding of the coordinates (the spacing of double precision numbers is 4e-12 mm at the z of
the tracker); in the test geometries the z of the wires of a plane are identical. It is not a physical tolerance on
the alignment of the wires, which is much larger than 1 nm: the geometries are ideal. A geometry with measured wire
positions is rejected; it would need another definition of the planes, not a larger tolerance.

What the test geometries give, with the z of the planes relative to `station::z()`:

| Geometry | Stations | z of the planes [mm] | Views of the planes |
|---|---|---|---|
| drift, v2026.03.06 (034) | tracker only, ID 40 | -5.01, 5.01 | X, U |
| | C3H6 | -7.52, 2.50, 12.52 | X, U, V |
| | carbon | -8.02, 2.00, 12.02 | X, U, V |
| generic drift (021) | all | -18, -6, 6, 18 | 0, -5, +5, 0 degrees |
| STT (035) | tracker only | -11.50, -7.17, -2.17, 2.17, 7.17, 11.50 | X, X, Y, Y, X, X |
| | C3H6 | 2.70, 7.03, 12.03, 16.36 | X, X, Y, Y |
| | carbon | -4.83, -0.50, 4.50, 8.83 | X, X, Y, Y |

### Planes along z

A plane has two numbers: its index in `planes()` of its station, and its position along z in the whole tracker,
`plane::along_z`. The positions count the planes of the stations taken along z, each station in the order of
`planes()`; stations without wires have no plane and take no position. By rule 5 this is the order of the planes by z
over the tracker, so it needs no check of its own. `get_plane_by_z_order(k)` returns the plane at position `k`, the
same object as in `planes()` of its station, and `plane_count()` is the number of planes of the tracker; both are
lookups in a table built with the tracker, and `get_plane_by_z_order()` throws `std::out_of_range` for `k` not less
than `plane_count()`. The test geometries have 242 planes (drift), 200 (generic drift) and 328 (STT).

The index of a plane is not the plane number of the geometry or of the DAQ channels. In the STT a plane of straws
(`planeXX`, `planeYY`) has two staggered layers, 4.33 mm apart: it has one DAQ plane number and two planes here, the
even tubes in the first and the odd tubes in the second. In the drift geometries the two numbers are the same.

## Place of a wire

`place(wire)` returns the `tracker_info::wire_place` of a wire:

| Member | Content |
|---|---|
| `station_index` | index along z of the station of the wire, `index_along_z()` |
| `view_index` | index of the view of the wire in `views()` of its station |
| `plane_index` | index of the plane of the wire in `planes()` of its station |
| `plane_along_z` | position along z of the plane of the wire in the tracker, `plane::along_z` |
| `wire_index` | identifier of the wire: its running index, 0 to `wire_count() - 1` |

The identifier counts the wires of the stations along z and, inside a station, in the order of `station::cells` (the
order in which the tracker builds them from the geometry). It is stable: the same geometry and configuration give the
same identifier. The place is looked up in a table built with the tracker; `place()` throws `std::out_of_range` for a
wire that is not of this tracker. `wire_count()` is the number of wires of the tracker.

For example, in the drift geometry, the wire of DAQ link 0, channel 0x10000 (station ID 0, plane U, first wire) is at
`{station_index 71, view_index 0, plane_index 1, wire_index 37138}` (`plane_along_z` omitted): station ID 0 is the
72nd along z, its wires start after the 37075 wires of the stations upstream of it, and its X plane (63 wires) comes
before the U plane in `station::cells`.

## Example

```cpp
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

const auto& tracker = instance<sand::geoinfo>().tracker();
for (std::size_t k = 0; k != tracker.stations().size(); ++k) {
  const auto& station = *tracker.get_station_by_z_order(k);
  for (const auto& view : tracker.views(station)) {
    // view.angle, view.wires
  }
  for (const auto& plane : tracker.planes(station)) {
    // plane.z, plane.wires
  }
}
for (std::size_t k = 0; k != tracker.plane_count(); ++k) {
  const auto& plane = *tracker.get_plane_by_z_order(k); // plane.along_z == k
}
const auto& place = tracker.place(tracker.wire_at(digit.channel()));
// place.plane_along_z: the position of the plane of the wire along z
```

## Tests

- `tests/standalone/geoinfo/tracker_cell`: `part_inside()` of the two shapes on cases calculated by hand.
- `tests/standalone/geoinfo/tracker_stations`: the rules on stations and wires built by hand: stations out of ID
  order found by ID, an unknown ID, duplicated IDs; stations sharing a DAQ link, duplicated DAQ channels;
  equal z keep the order of `stations()`; vertical
  wires; directions closer than the tolerance in one view, farther in two; the order and the wires of the planes, and
  their tolerance; the geometry errors: antiparallel wires in a view, the ends of a wire at different z, a wire without length, planes not
  separated, stations with planes not in order along z, a plane with wires of two views; the positions of the planes
  along z, over stations out of z order and a station without wires; the order of the identifiers;
  `std::out_of_range` for a station or a wire of another tracker, and for a position beyond the last plane.
- `tests/framework/021_geoinfo_generic_drift.json`, `034_geoinfo_tracker_drift.json`, `035_geoinfo_tracker_stt.json`
  (module in `tests/framework/030_modules`): on each geometry, each station found by its ID and the station of each ID;
  the stations strictly ordered along z, by `station::z()`, by their material layers and by their wires; the views
  (angles per station, each wire in one view within the tolerance, same orientation); the planes (z and DAQ plane number
  of their wires per station target, each wire in one plane with both ends at its z, one
  direction per plane); the positions of the planes along z, counted, in increasing z, and those of their wires; the
  identifiers counted along z; the places of a
  few wires given by DAQ channel, derived by counting the wires of the planes; the shape and the dimensions of the cell
  of every wire, with its depth or radius compared with the volumes of the geometry.
