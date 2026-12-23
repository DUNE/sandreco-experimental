# mc_truth

The Monte Carlo truth of the tracker digits and of the charged particles that made them. Library
`sand_tracker_mc_truth`, header `<mc_truth/mc_truth.hpp>`, namespace `sand::tracker::mc_truth`. The energy a true
particle loses along its motion (the fraction lost between two points, the fraction radiated in photons) is a file of
the module `sand::tracker::tracker_validation`, its only user: `energy_loss.hpp` in
`src/processes/tracker/validation/track_validation`.

It is the truth of the "ideal pattern recognition" (module `sand::tracker::tracker_ideal_tracks`) and of the
validation of the fitted tracks: which particle each digit belongs to, which digits each particle made, in which
order, and where the particle was on each wire plane. It is a library of functions, not framework data: a process calls
`make_event_truth()` with the objects of its context.

## For validation only

The truth does not exist on real data. A reconstruction component (seed, track finder, final fit, vertex, and every
library they use) must not use this library, directly or through another library: its results would look good on
simulation and could not be reproduced on data. Only these may use it:

- the validation modules (`src/processes/tracker/validation`): `tracker_ideal_tracks`, the tracks built from the
  truth; `tracker_validation` and `seed_validation`, the validation of the tracks and of the seeds against the truth
  ([docs/tracker/validation.md](../../../../../docs/tracker/validation.md));
- the validation library `sand_tracker_validation_truth_comparison` (`src/data/tracker/validation`);
- tests: standalone tests and framework test modules (`tests/`).

The ctest `mc_truth_boundary` enforces it. It fails, naming the target and its link path, when a target outside the
allow-list links `sand_tracker_mc_truth`, directly or through other targets (the link graph is written at configure
time); and, naming file and line, when a code file of `include/` or `src/` outside the allow-list includes a header
of this folder. The allow-list, with the reason of each entry, is `ALLOWED` in
`tests/code_rules/check_mc_truth_boundary.py`.

It depends on the edep-sim reader (`sand_edep_reader`), the geometry (`sand_geoinfo`, and a ROOT `TGeoNavigator` to
locate the end of each particle) and the particle table (`sand_particle_table`). It does not depend on the Kalman
library (`src/data/tracker/kalman_engine`), and the Kalman library does not depend on it: a module that fits
truth-assigned tracks links both.

## Usage

In a process, after the digitization:

```cpp
#include <mc_truth/mc_truth.hpp>

namespace mc = sand::tracker::mc_truth;

auto const& digits = get<sand::tracker::digits>("digi");
auto const truth   = mc::make_event_truth(instance<sand::edep_reader>(), digits, instance<sand::geoinfo>(),
                                          *instance<sand::root_tgeomanager>().navigator(),
                                          instance<sand::particle_table>());

auto const& d = truth.digits[i];            // digit i of the collection
d.owner;                                    // track id of the particle that set its TDC
d.shared();                                 // signals of more than one particle

for (auto const& p : truth.particles) {     // charged particles that own a digit, by track id
  p.digits;                                 // their digits along the motion
  p.digit_states;                           // true state on the plane of each of them
  p.end;                                    // kind of volume of its last point
  p.stops_in_tracker();                     // ends at rest inside the tracker envelope
}
```

## Content

| Function or type | Gives |
|---|---|
| `make_event_truth(tree, digits, geo, navigator, table)` | `event_truth`: the truth of every digit and of every charged particle that owns one |
| `digit_truth` | `owner`, the particle of the earliest signal of the digit, which set its TDC; `deposit`, the id of its energy deposit; `time`, the true time of that deposit on the plane of the wire; `particles`, all the particles with a signal, the owner first; `shared()` |
| `particle_truth` | track id, PDG code, charge; `digits`, the digits it owns ordered along its motion; `digit_states`, its true state on the plane of each; `crossings`, every crossing of a wire plane, in time order; `ends_inelastic`, `ends_at_rest`, `end` (`end_volume`: drift, stt, target, other or outside_tracker), `ends_in_tracker()` and `stops_in_tracker()` |
| `end_volume_kind(path, tracker_path)` | the kind of volume of a point from the full geometry path of its node |
| `plane_crossing` | true state on a plane: z, x, y, tx, ty, \|p\|, q/p, t and the sign of p_z |
| `make_digit_truth()`, `order_along_motion()`, `time_at_plane()`, `state_on_plane()`, `plane_crossings()`, `true_momentum()`, `ends_inelastic()`, `ends_at_rest()` | the steps of `make_event_truth()`, usable alone on constructed data (the standalone test `tracker_mc_truth`) |

## Rules

- **Owner.** The TDC of a digit is its earliest signal (`drift_fast_digi`: the earliest arrival time at the readout,
  smeared). The owner is the particle of that signal; among equal times, the lowest deposit id. A digit with signals of
  other particles is shared: the others contributed to its ADC, not to its TDC, and it belongs to the owner only.
- **Track ids.** Those of the edep-sim trajectories (`EDEPTrajectory::GetId()`, the contributor of the deposits): in a
  spill, the ids of the spill, unique over its interactions.
- **Order along the motion.** By the true time of the deposit that set the TDC, interpolated at the z of the wire
  (clamped to the ends of the deposit); equal times by position in the digit collection.
- **True state on the plane of a digit.** The deposit that set the TDC, a straight segment, at the z of the wire: the
  crossing of the plane when the deposit crosses it, the segment extended to the plane otherwise (the particle starts
  or ends in the cell). None if the deposit is parallel to the plane or the particle is at rest there.
- **Crossings.** Every plane z in [start, stop) of each deposit along its motion: a plane on the boundary of two
  deposits is crossed once.
- **Momentum.** \|p\| interpolated along the chord of the trajectory points nearest to the position. A trajectory that
  ends in a hadronic inelastic interaction (last point process 4, subtype 121) has \|p\| = 0 at its last point,
  although the particle reached it with its momentum: on that last chord \|p\| is extrapolated with the slope d\|p\|/ds
  of the previous chord.
- **Stops in the tracker.** The trajectory ends at rest (zero momentum at the last point, not an inelastic interaction;
  a decay in flight keeps its momentum) and its last point is anywhere inside the tracker envelope: the tracker volume
  of `sand::geoinfo` (path `tracker().path()`) and every volume in it, targets, frames, mylar and
  the air of chambers and modules included. The navigator finds the node of the last point; `end_volume_kind()` tells
  its kind from its path: a target (name with `Target`, or `_t_` in a generic station), a drift cell (`DriftModule`,
  gas or wires, or `_v_` in a generic station), a straw (`Straw`), or another volume of the tracker.
- **Particles.** Only the charged particles of the particle table: a particle missing from it (a nucleus without the
  extra table of light nuclei) or neutral is left out, and its digits keep it as owner.
- **Planes.** The wire planes are those of `sand::geoinfo::tracker_info` (`planes()` of each station,
  [docs/geoinfo_tracker_stations.md](../../../../../docs/geoinfo_tracker_stations.md)); the z of a digit is that of the
  plane of its wire.

## Tests

`tests/standalone/mc_truth` (executable `tracker_mc_truth`) checks the steps on constructed digits, deposits and
trajectory points: the owner and the shared digits, ties and NaN times, the order along the motion, the crossings in
both directions and on the boundary of two deposits, the true momentum at an inelastic end against the end at rest and
the decay in flight, and the lookups. The framework test `506_tracker_ideal_tracks` uses `make_event_truth()` on the
test sample of the image to check the tracks of `tracker_ideal_tracks`.
