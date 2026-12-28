# Tracker: architecture of the chain

This page is the target design of the tracker chain: the layers, the libraries and modules of each layer, the
purpose of each file, and the order in which the code moves there. Each step of the move is checked bit for bit, and
a reviewer can check every file against this page.

The page describes where the code is going, not where it is. The current code is described in
[pattern_recognition.md](pattern_recognition.md), [configuration.md](configuration.md),
[validation.md](validation.md) and the [Kalman pages](../kalman/README.md). The facts about the current code quoted
here (files, lines, duplicates) come from the inventory of issue 204 (phase 1). Every name on this page is
decided, and no item is open (section "Open items").

The chain is: spill slicer, hit builder, seed finder, track finder, and the validation (track validation, seed
validation, ideal tracks). The clustering module (`sand_tracker_clustering`) is outside the chain and is not
covered here.

## Rules

These rules hold for every file of the chain.

1. **Layers.** Each layer uses only the layers below it. No module depends on another module. No library depends on
   a module. A library of the chain is a service offered by a global data object (rule 12); code used by one module
   only is in the folder of that module.
2. **Every file has a purpose.** One recognisable concept per file, named after it. No file created only to hold
   leftover code, no file mixing unrelated code, no concept split across files without reason. For headers, rule 11
   says when a concept has a header of its own.
3. **Validation is separate from reconstruction.** Everything used only for validation or studies lives under
   validation, in its folders and its targets.
4. **One source for every piece of information.** One measurement model, one geometry convention, one definition of
   each value or tolerance. No duplicated formulas.
5. **No reinvented tools.** Use the types of `include/common/sand.h` first (`pos_3d`, `dir_3d`, …), then ROOT and
   the libraries already in the build (Boost), before writing anything by hand.
6. **Configuration and checks** (issue 193, [configuration.md](configuration.md)):
   - no defaults in the code; members start at NaN or a sentinel;
   - every key is read with `settings_reader.h`, on top of `cfg.at`, straight into the settings struct of the
     library: one line per key, checked in review;
   - the reference values, with unit and justification, live in the Doxygen Configuration table of each module or
     global;
   - **checks happen once, at the source**: a setting is checked by its owner where the configuration is read, a
     datum by its producer where it is made. Users state what they rely on as preconditions in their contracts and
     trust them: a library function does not re-check its settings or its input data on every call.
7. **Errors.** One exception type for configuration errors: `std::invalid_argument` through `UFW_EXCEPT`. The globals
   (fit service, seed service) put their own name in their messages, because ufw names only modules. Per-track
   failures are returned as a status. Messages are built with fmt.
8. **Contracts.** Every public class and function has its contract in the Doxygen of its header: what it takes,
   what it returns, what it guarantees, when it fails. Every contract has at least one test, which goes through what
   the chain uses (rule 10): a function that is not public has no contract of its own to test, and is tested through
   the public function that calls it.
9. **YAGNI.** No code without a current user. Code used only by its own tests is removed, unless it tests the file
   format. The one exception is an extension point for a decided next step: code that exists so that a step already
   in the plan can plug in is kept, with a comment naming that step. Examples are the algorithm step of the track
   finder for 18b, and what the conformal seeder of step 36 will reuse. This holds only for steps already in the
   plan, not for possible future needs. Accessors used only by tests are no exception: the tests that read values
   through them go with them.
10. **The tests do not decide the structure of the code.** A public function, a type or a separate file exists only if
    something other than a test uses it; a function used only in its own file is in the unnamed namespace of that file
    (rule 11), and a library exists only for the users of rule 12, never for its tests. The tests go through what the
    chain uses. The exception is the numerical formulas where a small error would not show in the final result: those of
    the Kalman core (Jacobians, material effects, wire distance), and the circle of the triplet seeder
    (`seeding::triplets::detail::circle_state()`), since the seed is refitted on the wires. They keep tests of their
    own, through a function in `detail` where they are not public.
11. **Headers.** A header holds one concept and has its name. What a single .cpp uses is in the unnamed namespace of
    that file. A header with a single user, tests excluded, is merged into that user when it is a detail of it; it
    stays on its own when it is a concept of its own. The headers of the modules, the data types of `include/tracker`
    and the code kept for a step already in the plan (rule 9) are not concerned.
12. **Libraries.** A library is a service that offers an algorithm. It exists only when different processes run the
    same calculation on different inputs, and a global data object offers it. Its public headers hold only the global
    and the types and functions needed to use it. Headers and code are in the folder of the global, in subfolders
    where needed. When the input is the same, the calculation runs once, in a process, and its result goes to the
    next ones as data.

Two examples of "checks once, at the source":

- the crossing interval of a hit is checked by the hit builder, which makes the hit; `make_time_windows` and
  `hits_per_window` state "every hit has a finite crossing interval" as a precondition;
- the planes are checked by geoinfo, which makes them, and the sites of a fit are built from them; the DAF states
  "the candidates of a site lie on the plane of the site" as a precondition and has no plane check of its own.

Known exceptions to rule 12, left as they are by the step "headers and libraries" of phase 3 and written here so
that they are not taken as a model:

- `hits_per_window()` (time windows library, `time_windows.hpp`): the seed finder and the track finder each compute
  the hits of every window from the same input, the store of hits and the windows of the spill slicer. By rule 12 the
  calculation runs once, in a process, and its result goes to the next ones as data; the library has no global. An
  issue of its own decides where the hits of each window are made and how they are stored.
- `make_event_truth()` (`sand_tracker_mc_truth`): the ideal tracks, the track validation and the seed validation
  each build the truth of the event from the same edep-sim event and the same digits. The library has no global. The
  issue on the truth of the event decides how the truth is made once and passed on as data; until then
  `sand_tracker_mc_truth` is unchanged.

A third exception, `seed_quality()` recomputed in the seed validation to count the seeds
whose quality fails (`seeds.quality_failures`, always 0), was removed by issue 207: the module reads chi2 and ndf from
the seeds, and the check of the framework test `512_tracker_seed_finder` keeps the rule "chi2 and ndf of a seed are
those of `seed_quality()`". The key `seeds.quality_failures` no longer exists; the studies before issue 207 keep their
numbers.

## Layers

Each layer uses only the layers below it. The arrows point from a user to what it uses. Layer 1, geometry, is
`sand_geoinfo` on main; the drift digitizations, the field and the material are below the chain and appear only
as dependencies. `include/common` (the `sand.h` types, the time ranges, and `utils/settings_checks.h`) is below
every layer and is not drawn.

```mermaid
flowchart BT
    subgraph L0 [0 Tracker types and time windows]
        TYPES["include/tracker: digi, hit, seed, track"]
        TW["sand_tracker_time_windows: windows, hits per window"]
    end
    subgraph L1 [1 Geometry]
        GEO["sand_geoinfo tracker_info: stations along z, views, places, planes"]
    end
    subgraph L2 [2 Kalman core]
        CORE["kalman_engine/kalman: measurement model, propagation, material, filter, DAF"]
    end
    subgraph L3 [3 Bridge]
        ENG["kalman_engine: global engine, the settings of the fit"]
        BR["kalman_engine/kalman_bridge: conversions, geometry for the Kalman"]
    end
    subgraph L4 [4 Seeding]
        SEED["sand_tracker_seeding: global seed_builder; utilities, triplets, seed fit interface"]
    end
    subgraph L5 [5 Track finding]
        FIND["track finder module: finding, road DAF"]
    end
    subgraph L6 [6 Modules]
        MOD["spill_slicer, hit_builder, seed_finder, track_finder"]
    end
    subgraph L7 [7 Validation]
        MC["sand_tracker_mc_truth"]
        VAL["sand_tracker_validation_truth_comparison: truth_comparison, association, comparison, statistics"]
        VMOD["track_validation, seed_validation, ideal_tracks"]
    end
    TW --> TYPES
    ENG --> CORE
    ENG --> GEO
    BR --> CORE
    BR --> GEO
    BR --> TYPES
    SEED --> BR
    FIND --> SEED
    FIND --> BR
    MOD --> FIND
    MOD --> SEED
    MOD --> ENG
    MOD --> BR
    MOD --> TW
    MC --> GEO
    MC --> TYPES
    VAL --> BR
    VAL --> MC
    VMOD --> VAL
    VMOD --> MC
    VMOD --> ENG
    VMOD --> BR
```

GitLab renders the diagram. The Doxygen pages show its source, which reads as a list of layers and dependencies. The
layers are those of the code, not of the targets: the core (layer 2), the bridge and the fit service (layer 3) are one
target, `sand_tracker_kalman_engine`, offered by the global `sand::tracker::kalman::engine` (rule 12), and the track
finding (layer 5) is code of the track finder module (rule 1). The formulas of the core are a target of their own,
`sand_tracker_tracker_kalman` (issue 210). The track finding uses the seed library for `to_kalman_state(seed)` and its
reseeding; the modules and the validation modules use the bridge for the conversions of the tracks, the hypotheses and
the wire hits (arrows added at step 3, found by the link graph of the code). No validation module uses the seed library
since issue 207, which removed the recomputed `seed_quality()` of the seed validation.

The time windows library exists since step 7b. Only the modules link it (`make_time_windows`, `hits_per_window`); it
links only the tracker types and the common types. The two time tests it held at step 7b, `in_half_open_interval` and
`in_closed_interval`, are in the unnamed namespaces of `triplet_seeding.cpp` and `road_daf.cpp`, their only users,
since the step "headers and libraries" (rule 11).

Targets and folders, bottom to top:

| Layer | Target | Kind | Folder |
|---|---|---|---|
| below | `settings_checks.h`, `settings_reader.h` | header only, no target | `include/common/utils` |
| 0 | tracker types | header only, no target | `include/tracker` |
| 0 | `sand_tracker_time_windows` | library | `src/data/tracker/time_windows` |
| 1 | `sand_geoinfo` (`tracker_info`) | library, on main | `src/data/common/geoinfo` |
| 2, 3 | `sand_tracker_kalman_engine`, global `sand::tracker::kalman::engine` | library | `src/data/tracker/kalman_engine`: the annealing filter in `kalman/`, the bridge in `kalman_bridge/` |
| 2 | `sand_tracker_tracker_kalman` | library | `src/data/tracker/tracker_kalman` |
| below | `sand_tracker_tracker_calibration`, global `sand::tracker::tracker_calibration` | library | `src/data/tracker/tracker_calibration` |
| below | `sand_tracker_tracker_material`, global `sand::tracker::tracker_material` | library | `src/data/tracker/tracker_material` |
| 4 | `sand_tracker_seeding`, global `sand::tracker::seeding::seed_builder` | library | `src/data/tracker/seeding`, utilities in `seeding/utilities` |
| 5, 6 | `sand_tracker_spill_slicer`, `sand_tracker_hit_builder`, `sand_tracker_seed_finder`, `sand_tracker_track_finder` | modules | `src/processes/tracker/<module>`; the track finding in the folder of the track finder |
| 7 | `sand_tracker_mc_truth` | library | `src/data/tracker/validation/mc_truth` |
| 7 | `sand_tracker_validation_truth_comparison`, global `sand::tracker::validation::truth_comparison` | library | `src/data/tracker/validation` |
| 7 | `sand_tracker_track_validation`, `sand_tracker_seed_validation`, `sand_tracker_ideal_tracks` | modules | `src/processes/tracker/validation/<module>`: `track_validation`, `seed_validation`, `ideal_tracks` (step 6) |

Installed headers (rule 11 and 12), since the step "headers and libraries": for `sand_tracker_kalman_engine`
`engine.hpp`, the core but `smoother.hpp` and the bridge; for `sand_tracker_seeding` `seed_builder.hpp` and
`seed_fit_interface.hpp`; for `sand_tracker_validation_truth_comparison` `truth_comparison.hpp`, `association.hpp`,
`comparison.hpp`, `statistics.hpp` and `output_files.hpp`; for `sand_tracker_time_windows` `time_windows.hpp`; for
`sand_tracker_mc_truth` `mc_truth.hpp`. The other files of a library are reached by its tests in the build tree.

**Library and class names go together.** ufw looks for the library of a module or global as `lib` followed by the
class name with `::` replaced by `_` (for example `libsand_tracker_hit_builder.so` for `sand::tracker::hit_builder`).
It scans every library of its search path only when that file is missing. So:

- the fit service keeps its class `sand::tracker::kalman::engine`, its key in `globals` and therefore its library
  name `sand_tracker_kalman_engine`;
- a module target is named `sand_tracker_<module>` and its class `sand::tracker::<module>`. Four classes lost the
  doubled "tracker" at step 7c: `tracker_hit_builder` became `hit_builder`, `tracker_track_finder` became
  `track_finder`, `tracker_ideal_tracks` became `ideal_tracks` and `tracker_validation` became `track_validation`.
  Their keys changed in every job of the repository, and the merge request of step 7c announces the change to the
  users of the chain.

### Below the chain: settings checks

`include/common/utils/settings_checks.h` (namespace `sand::utils`, next to `list.h`) holds what the owners of
settings duplicate today (inventory D10, D11): the sentinels `s_nan`, `s_unset_int`, `s_unset_count`, and the
check helpers `number`, `integer` and `first`, which return the reason of a failed check. It reads no JSON, and the
libraries use only this header.

`include/common/utils/settings_reader.h`, in the same namespace, is the strict reader of the job configuration, used
only by the owners of settings (modules and globals): `required` (a dotted path), `number`, `integer<T>`, `boolean`,
`text`, `numbers`, `integers<T>`, `choice` and `check`, which adds the name of the owner to the reason returned by a
`check()`. It works on top of `cfg.at` and converts nothing: `ufw::json` alone truncates 2.7 to 2 and wraps -1 for an
unsigned type, so the reader rejects them. Every failure is a `std::invalid_argument` that names the owner and the
full key. It replaces the JSON readers that each owner had (inventory D12).

`include/common/utils` is the place of the repository for generic tools; `include/common` itself holds data types.
It is below seeding, finding and validation, the users of the header. The bridge is not the place, because the
header is not about the Kalman, and neither is `include/tracker`, which holds data types only. The header knows
nothing of the tracker: it is offered to the whole repository, and the merge request that adds it says so. The same
holds for the reader.

Where step 7a departs from this page as it was, and why:

- Rule 6 named `cfg.at` alone. A plain `cfg.at(...).get<T>()` accepts cases that the owners rejected (2.7 or `true`
  for an integer, a negative count wrapped to a huge one, a wrong type with no key in the message), so the second
  header is the reader, and rule 6 names it. No case rejected before step 7a is accepted now.
- `check(daf_config)` keeps its hand-written comparisons, with messages that name the `daf.*` keys, instead of
  `sand::utils::number`: that helper requires a finite value, and `chi2_cut` and `final_prior_scale` may be infinite
  (the tests use `chi2_cut` infinite). Their ranges are unchanged.
- `daf_config::anneal_variance` starts at `false`: a boolean has no value outside its range. Its key is required, so
  the initializer is never what a fit uses.
- The particle-table check of `hypotheses` of the ideal tracks moved from the first `run()` to `configure()`. It calls
  `hypothesis_from_pdg`, the one source of that check, and rethrows its message as `std::invalid_argument` with the
  key.
- The engine reads all its keys, then checks the ranges of its three structs: with two errors in one configuration,
  it may report a different one first than before. Each error is still reported.
- The engine is built by its first user. The track finder asks for it in `configure()`; the hit builder and the ideal
  tracks ask for it in `run()`. In a job without the track finder its configuration errors therefore stop the job in
  the first event, not at configuration. Asking for it in `configure()` of every user is out of the scope of step 7a.
- `daf_status::invalid_config` is removed, since the DAF no longer checks its settings. The value
  `sand::tracker::track::fit_status::invalid_config` stays in the file format, documented as no longer produced.
- The checks of the validity of a hypothesis (`abs_charge`, mass) in `propagate`, `material_step` and `daf_fit` are
  removed: `hypothesis_from_pdg` makes every hypothesis, and a `static_assert` covers the hypothesis of the seed time.
  `check_energy_loss_hypothesis` stays, since it checks a property of the energy-loss model, not of the hypothesis.
- Unknown keys are treated as before: the engine rejects them, the other owners ignore them.
- The empty-store assert of the hit builder (inventory C12) and the output-path errors of the validations (path that
  cannot be normalised, path claimed twice) are configuration errors and throw `std::invalid_argument`.

### Layer 0: tracker types and time windows

**Tracker types** (`include/tracker`, header only). Data types only: no algorithm, no error reporting beyond the
checks of the file format.

| File | Purpose |
|---|---|
| `digi.h` | The drift digit of a wire |
| `wire_hit.h` | A hit, `wire_hit`: a digit on a wire (digit, channel, TDC) and its crossing-time interval, in the shared store `tracker_hits_store`; a type of its own, not a `reco::hit` (issue 209) |
| `seed.h` | A seed: a state at a z, its covariance and the keys of its hits |
| `track.h` | The fitted track of the file format: sites, hits on the track, fit summaries per hypothesis; `validate()` checks the format |

The time windows themselves are `sand::reco::timeranges` (`include/common/timerange.h`). The former
`include/tracker/time_windows.h` held no data type of its own (only the adapter `timed_hit` and two algorithms), so it
left `include/tracker` as a whole for the library below (step 7b).
`cluster.h` belongs to the clustering module, outside the chain.

**Time windows library** (`sand_tracker_time_windows`, folder `src/data/tracker/time_windows`, namespace
`sand::tracker`). The algorithms on hits and windows, used by the spill slicer, the seed finder and the track finder.

| File | Purpose |
|---|---|
| `time_windows.hpp/.cpp` | The windows of a store (`make_time_windows`, before step 7b a header of the spill slicer folder) and the hits of each window (`hits_per_window`); in the unnamed namespace of the .cpp, the time order of the store (`timed_hit`, `time_ordered_hits`, until the step "headers and libraries" in `timed_hit.hpp/.cpp`) |

The time tests were `seeding::time_in_window` and `finding::in_time_gate` (inventory D5) until step 7b. Both accept a time
from `earliest - tolerance` up to `latest + tolerance`. The window test excludes the upper end, because a window
is half-open; the gate on the crossing interval of a hit includes it. A single function cannot keep both behaviours,
so they stay two functions, each named and documented for its convention: `in_half_open_interval` and
`in_closed_interval`, side by side in `time_windows.hpp` at step 7b, in the unnamed namespaces of their only users
(`triplet_seeding.cpp` and `road_daf.cpp`) since the step "headers and libraries".

`make_time_windows` and `hits_per_window` state "every hit has a finite crossing interval" as a precondition and
do not check it: the hit builder does. The range checks of `margin` and `min_hits` belong to the spill slicer.

### Layer 1: geometry

`sand_geoinfo` (`tracker_info`) is the reference convention for the tracker geometry
([geoinfo_tracker_stations.md](../geoinfo_tracker_stations.md)): station IDs, stations along z, views and the place
of each wire (issue 203), and the planes of each station with one tolerance (issue 205). geoinfo guarantees that
every wire has a length and lies in a plane at constant z, and that the planes are in order along z over all the
stations. It stops the construction of the geometry otherwise.

The planes have one numbering over the tracker too, since phase-3 step 3: `plane::along_z`, the position of a plane
along z, counting the planes of the stations along z, with `get_plane_by_z_order()` and `plane_count()`; each plane
has the position of its station (`plane::station_index`), and each wire the position of its plane
(`wire_place::plane_along_z`). It replaces the numbering the track finder made for itself (`m_first_plane`, the
first plane of each station in its own list) and is the plane of a `located_hit`. No check is added: the order of the
planes over the stations, checked since step 2, is what makes this numbering the order by z.

The rest of the chain follows this convention and has no geometry definition of its own. These went at phase-3
step 2, except the last one:

| Before | Inventory | Replaced by |
|---|---|---|
| `seeding::station_layout` (stations by mean wire z, views by unfolded angle) and `seeding::wire_place` | 3.4, D16 | `place()` |
| the planes of the track finder (layout station plus z within `kalman::s_wire_plane_tolerance`) | 3.4, D17 | the planes of geoinfo |
| the site grouping of the ideal tracks (consecutive z within `mc_truth::s_plane_tolerance`) | 3.4, D17 | the planes of geoinfo |
| `mc_truth::wire_planes` (distinct z within 1e-6 mm) | 3.4, D17 | the planes of geoinfo |
| the same-plane check of the DAF (`s_plane_tolerance`, 1e-3 mm) | D9 | removed: a precondition of the DAF contract, guaranteed by the planes of geoinfo |
| `kalman::s_wire_plane_tolerance` (1 µm) | D9 | removed with its users: the track finder planes, and the checks of a Kalman wire (ends at the same z, length not zero), which are preconditions guaranteed by geoinfo |
| the station index by position in `stations()` in both validations | 3.6 | `place().station_index` (along z), since step 6; the `stations_with_digits` branch of the track validation, which wrote the old index, removed at step 6 |

On the three geometries compared in the inventory (drift v2026.03.06, the drift and STT test geometries),
`station_layout` and `place()` agree wire by wire, and so do the planes, so step 2 was checked bit for bit.

### Layer 2: Kalman core

Namespace `sand::tracker::kalman`, in two targets (issue 210): the formulas, plain functions with one file per concept,
in `src/data/tracker/tracker_kalman` (`<tracker_kalman/...>`, target `sand_tracker_tracker_kalman`), and the annealing
filter with its smoother in `src/data/tracker/kalman_engine/kalman` (`<kalman_engine/kalman/...>`, target
`sand_tracker_kalman_engine` of the global, rule 12). It keeps no plane tolerance. `smoother.hpp`, used by `daf.cpp`, is
not installed.

It owns the only measurement model: the wire time model and its inverses (earliest crossing time, drift radius from
a time, the side), the wire normal and the measurement variance. Every current copy (inventory D1, D2, D3) calls
these. Its interfaces use `pos_3d` and `dir_3d`. The RK4 inner loop takes the field as a `dir_3d`: the
timing measurement of step 4 found no cost (the numbers are in the commit), so it keeps no components of its own.
`daf_fit` and `propagate` no longer re-check their configurations on every call: their
preconditions are stated in their headers, and the owner (the fit service) checks the settings at configuration.
The DAF states "the candidates of a site lie on the plane of the site" as a precondition and has no plane check.

| File | Purpose |
|---|---|
| `include/tracker/state.h` | The 6-parameter state (x, y, tx, ty, t, q/p at z) and its covariance, `sand::tracker::state` (issue 210) |
| `expected_measurement.hpp/.cpp` | The measurement model: the predictions (`expected_distance`, `expected_tdc`) for a wire of geoinfo and the side of a state |
| `wire_axes.hpp/.cpp` | The unit vectors along and across a wire (issue 210) |
| `propagation.hpp/.cpp` | RK4 propagation of the state and its Jacobian in the field, with the material steps |
| `multiple_scattering.hpp/.cpp` | The Highland formula and its covariance |
| `energy_loss.hpp/.cpp` | The energy loss: mean, fluctuations, and the mixture of components, in a `boost::container::static_vector` |
| `material_step.hpp/.cpp` | The crossing of one layer: energy loss and scattering applied to the state |
| `update.hpp/.cpp` | Kalman update (Joseph form) |
| `smoother.hpp/.cpp` | RTS smoother |
| `track.hpp` | The input and result of a fit: sites, candidates, `daf_result` |
| `daf.hpp/.cpp` | The deterministic annealing filter; the positive-definite check uses ROOT (`ROOT::Math::CholeskyDecomp`) |

**Boost.** The hand-written `fixed_capacity_vector` is replaced by `boost::container::static_vector` (rule 5). The
development image has the Boost headers (1.75), which the tests already need. `energy_loss.hpp` is a public header, so
the CMake of `sand_tracker_tracker_kalman` declares Boost (`Boost::headers`) as a public dependency of the core, visible
to its users; before step 4 Boost was declared only for the tests (`tools/cmake/standalone_test.cmake`). The package
configuration of sandreco (`Config.cmake.in`) finds none of the dependencies of its targets, ROOT included, and step 4
leaves it so. `sand_geoinfo` already uses Boost (`boost::combine` in `ecal_info.cpp`) without declaring it: to be
reported to the geoinfo maintainers.

Where step 4 departs from this page as it was, and why:

- The products in the plane of a wire (the coordinate across the wire n . (x, y), the slopes along and across it)
  stay written with the two components of each vector of `wire_axes`. They are products of two
  components, not of 3-vectors: a `dir_3d` would add a z term 0 · dz, which changes the sign of a zero result and
  turns an infinite dz into a NaN. "No hand-written dot or cross" holds for the 3-vectors.
- The unit vectors (the direction of a wire, the bending frame, the direction of a triplet) are divided component by
  component: `dir_3d / a` and `Unit()` multiply by 1 / a, which rounds differently, and the outputs must stay the same.
- A mixture is filled with `add_component()`, which throws `std::length_error` through `UFW_EXCEPT` past the
  capacity. The construction from a list and `push_back()` past it throw the `std::bad_alloc` of Boost: a container
  of Boost cannot report through ufw, and both cases are tested.
- The positive-definite check of the DAF checks first that every element is finite: `CholeskyDecomp` rejects a pivot
  only when it is <= 0, so a matrix with a NaN would pass it. On the 30 Release samples the old and the new check
  agree on all 3.0 · 10^8 calls.
- The covariance of a station point is a 2 x 2 symmetric `SMatrix` (`xy_covariance`), and its position a `pos_3d`.
- The median of the best times of a time window is `TMath::Median`, 0.5 (a + b) instead of a + (b - a) / 2. The two
  can differ by one rounding; on the 30 Release samples they give the same value in all 30 194 windows (14 921 with an
  even number of hits). The window times are not in the outputs, and no stage of the tracker reads `best`.

### Layer 3: bridge between the tracker types and the Kalman

Two libraries from phase-3 step 3 to the step "headers and libraries", so that a user linked only the role it used.
Since that step the fit service, the bridge and the core are one target, `sand_tracker_kalman_engine`, in the folder
of its global (rule 12): a library is the service of a global, and the seed library and the validation, which use the
bridge, use the engine too or reach it through the modules.

**Fit service** (folder `src/data/tracker/kalman_engine`, namespace `sand::tracker::kalman`). The library keeps its
name because it holds the global `sand::tracker::kalman::engine`, whose class and key in `globals` are kept.

| File | Purpose |
|---|---|
| `engine.hpp/.cpp` | The `engine` global: reads and checks `max_step` and the DAF settings once |

**Conversions and geometry for the Kalman** (folder `src/data/tracker/kalman_engine/kalman_bridge`, headers
`<kalman_engine/kalman_bridge/...>`, namespace `sand::tracker::kalman`; the target `sand_tracker_kalman_bridge` in
`src/data/tracker/kalman_bridge` until the step "headers and libraries").

| File | Purpose |
|---|---|
| `track_conversion.hpp/.cpp` | A fit as a file track (`to_tracker_track`), the enums (direction, status, side) and the one copy of state and covariance between the two layouts (`write_stored_state`, `read_stored_state`), before step 3 written four times |
| `hypothesis_summary.hpp/.cpp` | The composition of the summary of a fit for one hypothesis (`hypothesis_summary`, with the stored code `stored_hypothesis`), used by `to_tracker_track` for the fit of the track and by `add_hypothesis_fit` for the other hypotheses |
| `kalman_wire.hpp/.cpp` | `located_hit`: a hit with its wire, the constants of the wire and its place in the geometry, built by `make_located_hit` from a key of the store, which replaces `seeding::seed_hit` and `finding::finder_hit` |

Moved out of the engine library at step 3 (`crossing_time` at step 1): `seed_quality` and the seed state
conversions went to the seed library (section "Layer 4: seeding"); `crossing_time` to the core (it is an inverse of
the time model); `make_hit` to the hit builder module, its only user. `tracker_hit.hpp/.cpp` is gone.

Where step 3 departs from this page as it was, and why:

- `located_hit` has one member more than planned, `geometry`, the wire of geoinfo (null for a hit made by hand on a
  wire of no geometry, in tests). The triplet seeder groups adjacent wires with `wire::is_adjacent()` of geoinfo;
  without the pointer it would call `wire_at()` a second time per hit, a search over the wires of the link.
- `hypothesis_summary.hpp` declares `stored_hypothesis` and `hypothesis_summary` besides `add_hypothesis_fit`: the
  summary of the fit stored in the track and that of each other hypothesis are one composition, so the file holds
  it and `to_tracker_track` calls it.
- The direction of p_z of a seed (+1 or -1) is checked by the seed library in `to_kalman_state(seed)` and
  `set_seed_state`, and that of a track by the conversions: the shared state copy takes the arrays only, and each
  owner of a stored state checks its own direction.
- `make_located_hit` does not check the key: the keys come from the store (`hits_per_window`, `key()`), which is their
  source. An unknown channel is refused by `wire_at()`.
- The track finder kept its own `finding::plane` (z and station) until step 5. Since step 5 the road walks the planes
  of geoinfo (`finding::plane_list`, see layer 5).

### Layer 4: seeding

Target `sand_tracker_seeding`, folder `src/data/tracker/seeding`, namespace `sand::tracker::seeding`. The
utilities, the triplet seeder and the seed service, as today, but on geoinfo, with the vectors of
`include/common/sand.h` and no hand-written dot or cross product. It uses the bridge only for what it uses: the wire
geometry, `located_hit` and the state copy; it links `sand_tracker_kalman_engine`, which holds the bridge. Its
installed headers are `seed_builder.hpp`, the global, and `seed_fit_interface.hpp`, what the modules use;
`seed_builder` holds the settings of the seeder behind a `std::unique_ptr`, so that its header does not include
`triplet_seeding.hpp`.

The utilities are four files in the subfolder `seeding/utilities`:

| File | Purpose |
|---|---|
| `utilities/wire_groups.hpp/.cpp` | Groups of hits of adjacent wires of one view (`wire_group`, `make_groups`) |
| `utilities/station_points.hpp/.cpp` | Points of a station from the groups of two or three views, with their covariance (`station_point`, `point_config`) |
| `utilities/bending_frame.hpp/.cpp` | The frame of the field: its direction and the bending plane, as `dir_3d` |
| `utilities/seed_time_fit.hpp/.cpp` | The time fit of a seed through its wires (`fit_config`, `fit_seed`) |

The rest of the library:

| File | Purpose |
|---|---|
| `triplet_seeding.hpp/.cpp` | The triplet seeder: three stations, the circle in the bending plane, the seed state (`triplet_settings`, `build_triplet_seeds`; `detail::circle_state`, the triplets internal) |
| `seed_builder.hpp/.cpp` | The seed service, a ufw global: reads and checks the seeding settings once and builds the seeds of a window |
| `seed_fit_interface.hpp/.cpp` | How a seed enters the fit: the seed state conversions (`to_kalman_state(seed)`, `set_seed_state`), `seed_quality` with its result, on the located hits of the seed, and `s_seed_time_particle` |

`seeding_utilities.hpp/.cpp` disappears (done at step 7b). Before, it held the layout, the groups, the points, the
bending frame, the time fit, the window test, `seed_hit`, the check helpers and the sentinels (inventory M4). The
layout goes to geoinfo and `seed_hit` becomes `located_hit` of the bridge. The window test goes to the time windows
library, and the check helpers and sentinels to `settings_checks.h`.

`seed_fit_interface` is a set of free functions and a result type, not an abstract class. Its header comment says
so, and so does the section "Glossary". The conformal seeder of step 36 is a second seeder: it reuses the
utilities and `seed_fit_interface`, and the comments of those files name step 36.

### Layer 5: track finding

Files of the track finder module, folder `src/processes/tracker/track_finder`, namespace `sand::tracker::finding`.
The library `sand_tracker_finding` of step 5 (`src/data/tracker/finding`) went at the step "headers and libraries":
its only user is the track finder (rule 1); before step 5, too, the code was inside the module folder.

| File | Purpose |
|---|---|
| `finding.hpp/.cpp` | The iterations of the track finding over the seeds of a window: seed order, used hits, judging, pruning and refit, reseeding through a step given by the caller (`find_tracks`, `finder_config`) |
| `road_daf.hpp/.cpp` | The road of a seed, plane by plane with the distance and time gates, fitted with the DAF (`road_daf`, `road_config`) |

Each settings struct is checked in the file that defines it, as in the seed library: the checks of
`settings_check.cpp` move to `finding.cpp` and `road_daf.cpp`, with the helpers of `settings_checks.h`. The module
reads its keys straight into `finder_config` and `road_config`, with no field-by-field copy (inventory D18). The
algorithm step that `find_tracks` calls is the extension point of the combinatorial Kalman (18b), and its comment
says so.

At step 5 the library linked the Kalman core, the bridge (`located_hit`), the seed library (`to_kalman_state(seed)`)
and `sand_geoinfo` (the plane type of the road). Since the step "headers and libraries" these are links of the
module, and the test `tracker_finding` links the library of the module and includes `finding.hpp` and `road_daf.hpp`
from its folder, through `find_tracks()` and `road_daf()` as before.

Where step 5 departs from this page as it was, and why:

- `settings_checks.h` does not exist yet: step 7 creates it for every owner of settings (done at step 7a, which
  removed `check_helpers.hpp` and moved the sentinels). Until then the checks of
  `finding.cpp` and `road_daf.cpp` use `check_helpers.hpp`, internal to the library and not installed, which holds the
  helpers of the former `settings_check.cpp` (they differ from those of the seed library by a bound that can be
  exclusive, needed for `used_weight` < 1). The helpers of the seed library are internal to it by their documentation.
- The road takes the planes as `plane_list`, the pointers to the planes of geoinfo in the order of
  `get_plane_by_z_order()`, rather than the tracker itself: the road needs only the z and the station of an ordered
  sequence of planes, and a smaller interface keeps it independent of the rest of the geometry (the tests can then
  build planes by hand, a consequence and not the reason). The list is a view for one call: the module builds it in
  each `run()` and keeps no pointer to the geometry between events (since step 6; at step 5 it was a member filled
  once). The road reads `z` and `station_index` of the same planes, in the same order, so the outputs stay the same.
- The module keeps its `settings`, which now holds `finder_config` and `road_config` with the algorithm and the
  direction, and `configuration()`: the copy of D18 is gone, the removal of the two is step 7.
- `in_time_gate` stays in `road_daf.hpp`: the time windows library it moves to does not exist yet (moved at step 7b,
  as `in_closed_interval`).
- The standalone test of the library is `tracker_finding` in `tests/standalone/finding`: it tests the library, not the
  module, and gains the checks of the two settings structures with their messages.

### Layer 6: modules

Thin modules: they read their configuration, call the libraries and write their data. Folder
`src/processes/tracker/<module>`, namespace `sand::tracker`.

| Module (target) | Files | Purpose |
|---|---|---|
| spill slicer (`sand_tracker_spill_slicer`) | `spill_slicer.hpp/.cpp` | Reads and checks `margin` and `min_hits`, writes the time windows of the spill |
| hit builder (`sand_tracker_hit_builder`, class `hit_builder`) | `hit_builder.hpp/.cpp` | Builds the store of hits from the digits; `make_hit`, a private static member function of the class, comes from the engine library and checks the hit it makes, its crossing interval included |
| seed finder (`sand_tracker_seed_finder`) | `seed_finder.hpp/.cpp` | Calls the seed service on each window and writes the seeds |
| track finder (`sand_tracker_track_finder`, class `track_finder`) | `track_finder.hpp/.cpp`, `finding.hpp/.cpp`, `road_daf.hpp/.cpp` (layer 5) | Reads the finding settings, calls `find_tracks` on each window with the seeds and the reseeding of the seed service, writes the tracks |

### Layer 7: validation

Everything used only for validation: separate folders and targets, on the allow-list of the MC truth boundary
(`tests/code_rules/check_mc_truth_boundary.py`: `src/data/tracker/validation`, `src/processes/tracker/validation` and
`tests`). In this layer since step 6.

**MC truth** (`sand_tracker_mc_truth`, folder `src/data/tracker/validation/mc_truth`; the target keeps its name, and
its headers are still reached as `<mc_truth/...>`). Truth per digit and per particle, the crossings of the planes of
geoinfo and the true state on a plane (`mc_truth.hpp`). The energy a true particle loses along its motion, the
fractions lost and radiated in photons (`energy_loss.hpp`, in the truth library from step 6), is a file of the track
validation module, its only user, since the step "headers and libraries". `wire_planes` and `s_plane_tolerance` went
at step 2 (layer 1). `make_event_truth()` is a known exception to rule 12 (section "Rules").

**Validation library** (`sand_tracker_validation_truth_comparison`, folder `src/data/tracker/validation`, namespace
`sand::tracker::validation`, headers `<validation/...>`; `sand_tracker_validation` until the step "headers and
libraries"). The former `validation_metrics` of the track validation and the code the two validation modules copied
from each other (inventory D13, D14). It removed the only module → module link: the seed validation linked the track
validation for `validation_metrics.cpp`. Since the step "headers and libraries" it is offered by the global
`sand::tracker::validation::truth_comparison` (rule 12), which holds the least purity of a match (`min_purity`, until
then a key of each module) and the registry of the output paths of the two modules (until then a static of
`output_files.cpp`). The other settings that the two modules share, `reconstructable.min_hits` and
`reconstructable.min_stations_with_digits`, stay keys of each module: the jobs set them per module (job 509 uses 5
and 1, the reference values are 10 and 2).

| File | Purpose |
|---|---|
| `association.hpp/.cpp` | Track or seed to particle association, track classes, the reconstructable cut, the truth of a particle common to both validations (`particle_info`) |
| `comparison.hpp/.cpp` | Comparison of a fitted or seed state with the truth: residuals, pulls, side, hypothesis |
| `statistics.hpp/.cpp` | Statistics of a sample for the summaries: core (`s_core_sigmas`, `s_core_iterations`), quantiles, tails, the JSON summary of a sample (`sample_summary`, with the scale of its tail) |
| `truth_comparison.hpp/.cpp` | The global: `min_purity`, the registry of the output paths |
| `output_files.hpp/.cpp` | The output files of the validation modules: the claims of the paths in the registry of the global (`output_claims`, claimed at configuration, freed by the destructor), the JSON of a summary (`nan_to_null`), the end of the ROOT file and the report of a write failure |

Links: `sand_tracker_validation_truth_comparison` links `sand_tracker_mc_truth` (public, its headers use the truth
types) and ROOT RIO; the track and seed validations link it, and neither links the other.

`validation_summary.py`, the script that tabulates the JSON summaries ([validation.md](validation.md)), is in
`tools/` since step 6. It is a tool for people and has users, so rule 9 keeps it.

**Modules** (`src/processes/tracker/validation/<module>`, since step 6). Classes, targets, source files and keys have
the names of their folders since step 7c (section "Layers").

| Module (target) | Folder | Files | Purpose |
|---|---|---|---|
| track validation (`sand_tracker_track_validation`, class `track_validation`) | `track_validation` | `track_validation.hpp/.cpp` (Doxygen of the module, configuration, `run()`, end of the job), `track_validation_output.cpp` (the histograms and trees of the output file, `book()`), `track_validation_summary.cpp` (the JSON summary, `write_summary()`), `track_validation_internal.hpp` (names shared by these files), `energy_loss.hpp/.cpp` (the energy a true particle loses) | Efficiency, purity, resolutions and pulls of the tracks |
| seed validation (`sand_tracker_seed_validation`) | `seed_validation` | `seed_validation.hpp/.cpp` (Doxygen, configuration, `book()`, `run()`, end of the job), `seed_validation_summary.cpp` (the JSON summary, with the bins and fractions only it uses), `seed_validation_internal.hpp` | The same for the seeds; views of a seed from `views()` of geoinfo |
| ideal tracks (`sand_tracker_ideal_tracks`, class `ideal_tracks`) | `ideal_tracks` | `ideal_tracks.hpp/.cpp`, not split | Tracks built and fitted from the MC truth, the reference of the validation |

`run()` of the track validation (about 330 lines) stays whole: its parts (truth of the particles, association, rows
of the tracks, rows of the particles) share local variables and lambdas, and splitting it would mean new member
functions with new interfaces, not a role already apart. Both validations number the stations along z
(`place().station_index`) and keep the number of stations with digits of a particle; the track validation no longer
writes the `stations_with_digits` branch (step 6, the one changed output of the step).

Where step 6 departs from this page as it was, and why:

- `energy_loss_fraction`, `radiated_fraction` and `emitted_photon` went to the truth library (`energy_loss.hpp`), not
  to `comparison`: they describe the true particle and compare nothing with the reconstruction.
- The quantiles and the polar angles stay ours: `TMath::Quantiles` (type 7), `TMath::Median`, `TVector3::Theta()`
  and `TLorentzVector::P()` compute the same quantities but not the same bits (measured on random samples:
  differences in 3 to 24 % of the quantiles and in 5 to 19 % of the angles and momenta), so they would change the
  outputs.
- The core of the summaries takes its width and iterations as named constants (`s_core_sigmas`, `s_core_iterations`)
  passed explicitly, instead of default arguments.
- `sample_summary` keeps the two definitions of the tail, made explicit by `tail_scale`: the pulls on the values, dp/p
  and the residuals in units of the core. Until issue 207 the seed validation counted every tail on the values; since
  then it counts them as the track validation does ([validation.md](validation.md)), a change of an output of the
  seed validation (the tail_3 of dp/p and of the residuals in its summary).
- The reading helpers (`number`, `count`, `text`) and `check_common` stay copied in the two validation modules until
  step 7 (`settings_checks.h`, `cfg.at`); step 7a replaced the helpers with `settings_reader.h`, step 7b the two
  copies of `check_common` with `check_common_settings()` of the validation library. The common part of
  the truth of each particle in `run()` (production, stations with digits, reconstructable) stays in each module: the
  rest of that block differs between them.
- A track validation and a seed validation writing the same file now stop at configuration (one registry), as two
  instances of one module already did; the message names the module that holds the path.
- The end of the ROOT file (`close_root_file`) is tested only when it succeeds: a write error of ROOT cannot be
  produced in a test (ROOT does not open `/dev/full`).

## Glossary

One meaning per term, in the whole chain.

| Term | Meaning |
|---|---|
| station ID | The identifier of a station: the supermodule of the `geo_id` of its wires, stored in `station::supermodule`. Found with `get_station_by_ID()`. Not a position in any list |
| station index along z | The position of a station along z (by `station::z()`, the centre of the station box), upstream first; `place().station_index`, `index_along_z()`, and the inverse `get_station_by_z_order()`. The only station numbering of the chain besides the ID |
| view, view index | The wires of a station with the same direction, antiparallel wires included (angle folded into [-pi/2, pi/2)); the index is the position in `views()` of the station, by angle: U, X, V on the drift geometry. Local to its station |
| plane | The wires of a station at one z, within the one plane tolerance of geoinfo; every wire lies in a plane, both ends at that z. A site of a fit is on a plane. Its index is its position in `planes()` of its station; its position along z in the tracker is `plane::along_z` (`get_plane_by_z_order()`), the only plane numbering over the tracker |
| wire place | `tracker_info::wire_place`: station index along z, view index, plane index in the station, plane position along z in the tracker, wire index (the running identifier of the wire, 0 to `wire_count() - 1`, counted along z) |
| wire hit | `sand::tracker::wire_hit` (`include/tracker/wire_hit.h`): a hit of the store `tracker_hits_store`, one per digit, with its digit, channel, TDC and crossing interval. Not a `reco::hit` |
| located hit | `kalman::located_hit` of the bridge, made by `make_located_hit` from a key of the store: a wire hit with its wire of geoinfo, the constants of the wire and its wire place, as the seeding and the track finding use it. Named so since step 7b (before: `kalman::wire_hit`), so that "wire hit" has one meaning |
| site | Kalman: a z where the fit has measurements, with its candidates, all on the plane of the site |
| candidate | Kalman: one possible measurement of a site, a wire with its TDC and a side (+1 or -1); a digit gives two candidates, one per side. The DAF gives each a weight |
| seed | A starting state for the fit (position, direction, time, q/p at a z) with its covariance and the keys of its hits |
| seed fit interface | How a seed enters the fit: free functions (state conversions, `seed_quality`) and a result type, in `seed_fit_interface.hpp`. Not an abstract class: every seeder fills a `seed`, and the fit takes it through these functions |
| track | The fitted track of the file format (`sand::tracker::track`): sites, hits on the track and a summary per hypothesis |
| hypothesis | The particle assumed by a fit (PDG code, mass, charge), from `sand::particle_table`; electrons are not a fit hypothesis (`sand::is_electron`) |
| fit service | The `engine` global: the fit settings |
| seed service | The `seed_builder` global: the seeding settings and the seeds of a window |
| precondition | What a function relies on and does not check, stated in its contract; the producer of the setting or datum checks it, once |

## From today to the target

Every file and main type of the inventory (section 1), and where it goes. "Removed" gives the reason.

### Tracker types

| Today | Target |
|---|---|
| `include/tracker/digi.h` | unchanged |
| `include/tracker/hit.h` | `include/tracker/wire_hit.h`, class `wire_hit` (issue 209, merged at step 7b): digit, channel, TDC and `crossing_interval()`, no longer a `reco::hit` (no centre, axis or width) |
| `include/tracker/seed.h` | unchanged |
| `include/tracker/track.h` | unchanged; `validate()` kept: it checks the file format |
| `include/tracker/time_windows.h`: `timed_hit`, `time_ordered_hits` | time windows library, `timed_hit.hpp/.cpp`; the finiteness check of the crossing interval becomes a precondition; since the step "headers and libraries" in the unnamed namespace of `time_windows.cpp` |
| `include/tracker/time_windows.h`: `hits_per_window` | time windows library, `time_windows.hpp/.cpp` |
| `include/tracker/cluster.h` | unchanged, outside the chain |

### Kalman core (`src/data/tracker/kalman`, since the step "headers and libraries" `kalman_engine/kalman`)

| Today | Target |
|---|---|
| `state.hpp` | core; `state::charge()`, `state::direction_cosines()` removed (no user); `momentum(state, hyp)` removed (used only by a test of the DAF) |
| `particle.hpp` | core, unchanged |
| `propagator.hpp/.cpp` | core; field as `dir_3d` at the interface (step 4); no per-call settings check; `propagation_result::path_length` removed (computed, used by nobody) |
| `material.hpp/.cpp` | core; `fixed_capacity_vector` replaced by `boost::container::static_vector` (step 4, with `add_component()`); Boost declared in the CMake of the core |
| `measurement.hpp/.cpp` | core; ends as `pos_3d` (step 4); gains the inverses, the normal and the variance; the drift relation in its own `drift_model.hpp`; `s_wire_plane_tolerance` removed, the same-z check of the wire ends becomes a precondition |
| `filter.hpp/.cpp` | core, unchanged |
| `track.hpp` | core, unchanged |
| `daf.hpp/.cpp` | core; ROOT Cholesky (step 4, after a finiteness check); the same-plane check and its `s_plane_tolerance` removed (a precondition); no per-call settings check; variance from the model |
| `session.hpp/.cpp` | core; `session::wire_time` and `session::has_material` removed (used only by tests) |

### Engine library (`src/data/tracker/kalman`, target `sand_tracker_kalman_engine`)

The moves of this table went at step 3; the reading with `cfg.at`, the error types and the removal of the accessors
used only by tests are step 7.

| Today | Target |
|---|---|
| `engine.hpp/.cpp` | fit service, `kalman_engine/engine.hpp/.cpp`; reads with `cfg.at`, its JSON helpers (engine.cpp:21–125) removed; errors as `std::invalid_argument`; `engine::material()` removed (used only by tests) |
| `station_material.hpp/.cpp` | fit service, `kalman_engine/station_material.hpp/.cpp`; `layers()` removed (used only by tests) |
| `hypothesis.hpp/.cpp` | bridge, with `is_electron(pdg)` |
| `tracker_hit.hpp/.cpp`: `crossing_time` | core, `measurement.hpp/.cpp` |
| `tracker_hit.hpp/.cpp`: `make_hit` | hit builder module, a private static member function of the class (after step 7b; at step 3 in `make_hit.hpp/.cpp`) |
| `track_conversion`: `to_tracker_track` ×2, `to_tracker_direction`, `to_tracker_status`, layout checks | bridge, `track_conversion.hpp/.cpp`, with one state copy |
| `track_conversion`: `add_hypothesis_fit` and the summary composition | bridge, `hypothesis_summary.hpp/.cpp` |
| `track_conversion`: `to_wire_geometry` | bridge, `kalman_wire.hpp/.cpp` |
| `track_conversion`: `to_kalman_state(seed)`, `set_seed_state`, `seed_quality` ×2, `seed_quality_result`, `seed_quality_status`, `wire_lookup`, `s_seed_time_hypothesis` | seeding, `seed_fit_interface.hpp/.cpp` (after step 7b `seed_quality_status` removed: `ok()` is an empty reason; `wire_lookup` removed: `seed_quality()` takes the located hits of the seed) |
| `track_conversion`: `to_kalman_track` ×2, `refit_weights`, `to_kalman_state(track, site)`, `to_kalman_direction` | removed: the refit-from-file path has no user besides tests; test 505 keeps the write and read check of the format, without the refit |

### Seeding (`src/data/tracker/seeding`)

| Today | Target |
|---|---|
| `seeding_utilities`: `station_layout`, `wire_place` | removed (step 2): geoinfo `place()` |
| `seeding_utilities`: `seed_hit` | removed (step 3): bridge `located_hit` |
| `seeding_utilities`: `wire_group`, `make_groups` | `utilities/wire_groups.hpp/.cpp` |
| `seeding_utilities`: `station_point`, `point_config`, `make_station_points` | `utilities/station_points.hpp/.cpp` |
| `seeding_utilities`: `bending_frame`, `make_bending_frame` | `utilities/bending_frame.hpp/.cpp`, on `dir_3d` (step 4) |
| `seeding_utilities`: `fit_config`, `fit_seed` | `utilities/seed_time_fit.hpp/.cpp` |
| `seeding_utilities`: `time_in_window` | time windows library, `time_windows.hpp`, next to the gate of the track finding |
| `seeding_utilities`: `dot`, `cross` | removed (step 4): `dir_3d::Dot`, `dir_3d::Cross` |
| `seeding_utilities`: `detail::number`, `integer`, `first`, sentinels | `include/common/utils/settings_checks.h` |
| `triplet_seeding.hpp/.cpp` | unchanged role; on geoinfo places and `dir_3d`; its `dot`, `cross` removed (step 4) |
| `seed_builder.hpp/.cpp` | unchanged role; `layout()` removed; reads with `cfg.at`, its JSON helpers removed |

### MC truth (`src/data/tracker/mc_truth` before step 6)

| Before | Target |
|---|---|
| `mc_truth.hpp/.cpp` | `src/data/tracker/validation/mc_truth` (step 6); `wire_planes`, `s_plane_tolerance` removed (geoinfo planes, step 2); `energy_loss.hpp/.cpp` added (step 6) |
| `README.md` | moved with it (step 6) |

### Modules (`src/processes/tracker`)

| Today | Target |
|---|---|
| `hit_builder/tracker_hit_builder.hpp/.cpp` (`tracker_hit_builder`) | `hit_builder/hit_builder.hpp/.cpp` (`hit_builder`), with `make_hit`, which checks the crossing interval of each hit |
| `spill_slicer/spill_slicer.hpp/.cpp` | unchanged role; the range checks of its settings stay here only |
| `spill_slicer/make_time_windows.hpp` | time windows library, `time_windows.hpp/.cpp`; its checks of the settings and of the hits removed (spill slicer and hit builder check them) |
| `seed_finder/seed_finder.hpp/.cpp` | unchanged role; `counters()` removed (no user); stale "default" text of its Doxygen fixed (inventory C9) |
| `track_finder/tracker_track_finder.hpp/.cpp` (`tracker_track_finder`) | `track_finder/track_finder.hpp/.cpp` (`track_finder`); `settings`, its copy into `finder_config` (removed, step 5) and `configuration()` removed; planes from geoinfo (step 5) |
| `track_finder/finding.hpp/.cpp` | finding library (step 5); `finder_hit` replaced by `located_hit` (step 3); sentinels from `settings_checks.h`; back in the folder of the module at the step "headers and libraries" |
| `track_finder/road_daf.hpp/.cpp` | finding library (step 5); `in_time_gate` moves to the time windows library; back in the folder of the module at the step "headers and libraries", `in_closed_interval` in its unnamed namespace |
| `track_finder/settings_check.cpp` | removed: the checks move to `finding.cpp` and `road_daf.cpp` (step 5), the helpers to `settings_checks.h` (step 7) |
| `ideal_tracks/tracker_ideal_tracks.hpp/.cpp` (`tracker_ideal_tracks`) | `validation/ideal_tracks/` (step 6); class `ideal_tracks` (step 7); sites from geoinfo planes |
| `validation/tracker_validation.hpp/.cpp` (`tracker_validation`) | `validation/track_validation/`, split by role (step 6); class `track_validation` (step 7); `stations_with_digits` branch removed (step 6) |
| `validation/validation_metrics.hpp/.cpp` | validation library, `association`, `comparison` and `statistics`; the energy fractions to `mc_truth/energy_loss` (step 6) |
| `validation/validation_summary.py` | `tools/` (step 6) |
| `validation/seeds/seed_validation.hpp/.cpp` | `validation/seed_validation/`, split by role (step 6); `least_views` on geoinfo `views()` |
| the copies in both validations: `sample_summary`, `nan_to_null`, `normal_path`, `log_write_failure`, `claim_output` and its registry, the end of the ROOT file | validation library, `statistics` and `output_files` (step 6) |
| `clustering/` | unchanged, outside the chain |

### Tests and text

- The accessors used only by tests (`engine::material()`, `station_material_budget::layers()`,
  `tracker_track_finder::configuration()`) are removed, with the test cases that read values through them. The
  configuration tests keep only the error cases (missing key, wrong type, out-of-range value), checked through
  `configure()` of the module or the construction of the global. The mapping from keys to fields is one line per key
  and is checked in review.
- The other test-only items of the inventory (4.4) are removed, as listed above, with their tests.
- Stale text: the "default" wording of `seed_finder.cpp` (inventory C9) and of
  [pattern_recognition.md](pattern_recognition.md) (inventory C10), which becomes "reference values".

## Phase-3 steps

Each step is one or a few commits. "Done" for every step means:

- the job files are generated afresh;
- the loader trace is taken on the new install (which library ufw loads for each module and global);
- the outputs are compared bit for bit against a declared base;
- Doxygen builds with no new warning;
- the full ctest and the CI reproduction pass.

What each step adds to that:

| Step | Scope | Done when |
|---|---|---|
| 1. One measurement model in the core | The inverses of the wire time model, the wire normal and the measurement variance in `measurement.hpp`; the drift relation in `drift_model.hpp`; `crossing_time` moved to `measurement.hpp`; every copy (inventory D1, D2, D3) calls them | No formula of the time model, the normal or the variance outside `measurement.hpp/.cpp` and `drift_model.hpp`; outputs identical |
| 2. Geometry | `station_layout`, `wire_place`, the track finder planes, the ideal tracks grouping and `mc_truth::wire_planes` replaced by geoinfo; the same-plane check of the DAF and `s_wire_plane_tolerance` removed, as preconditions guaranteed by the geoinfo planes; the checks of the order of the planes over the stations and of the length of the wires moved to geoinfo | No geometry definition and no plane tolerance outside geoinfo; outputs identical (the inventory comparison shows the places agree) |
| 3. Split of the engine | Fit service and bridge as two libraries; `wire_hit` (now `located_hit`) and `is_electron` in the bridge; `seed_fit_interface` in the seed library; `make_hit` in the hit builder; the seed library no longer links the fit service | Target graph as in section "Layers"; outputs identical |
| 4. Vectors and tools | `pos_3d` and `dir_3d` instead of `std::array<double,3>` in the interfaces of the core and of seeding; no hand-written dot or cross; `atan2` of a wire replaced by `wire::angle()`; the RK4 inner loop keeps components only with a timing measurement. The other hand-written tools: ROOT Cholesky in the DAF, `boost::container::static_vector` in the material code with Boost declared in the CMake of the core, the medians, the list joins (`fmt::join`) | No `std::array<double,3>` in a public interface of the chain and no hand-written tool of inventory 4.2 left; the timing measurement written in the commit; the undeclared Boost use of geoinfo reported to its maintainers; outputs identical |
| 5. Track-finding library | `finding` and `road_daf` in `sand_tracker_finding`; checks split by file; the module reads into the library settings, no copy (`wire_hit`, now `located_hit`, replaced `finder_hit` at step 3) | The track finder module only reads, calls and writes; outputs identical |
| 6. Validation separate | Validation library, MC truth under validation, ideal tracks moved, `validation_summary.py` to `tools/`; the folders of the validation modules and the split of the two large files by role, decided here from the code; `stations_with_digits` branch removed and the validations on `place().station_index` | No module → module link; the folders and files of the modules described in this page; the one changed output (the removed branch) declared in the commit, all other outputs identical |
| 7. Configuration, checks and errors uniform, cleanup | `settings_checks.h` used by every owner of settings; every module reads with `cfg.at`; checks once, at the source: no per-call check of settings in `daf_fit`, `propagate`, `make_time_windows`, the crossing interval of a hit checked by the hit builder only; `std::invalid_argument` for every configuration error, including the `UFW_ASSERT` on the input store (inventory C12) and the "no field" of the seed service; messages with fmt; the time tests of the time windows library; dead code and test-only accessors removed with their tests; names (the four classes and targets of section "Layers"), with every job of the repository updated; contracts in the headers, each with a test; chain tests moved to framework group 500 | Every public function of the chain has its contract in its header and a test; the job configurations changed only in the renamed module keys, and the merge request announces the new keys; outputs otherwise identical |

Step 7 is done in three parts, each with its own "done":

- **7a** (done): `settings_checks.h` and `settings_reader.h`, every owner reads with the reader into the library
  structs, the per-call checks of settings in `daf_fit`, `propagate` and `make_time_windows` and of the crossing
  interval in `make_time_windows` and `time_ordered_hits` removed and written as preconditions, the crossing interval
  checked by the hit builder, `std::invalid_argument` for every configuration error. Outputs identical. The
  departures are in section "Below the chain: settings checks".
- **7b** (done): issue 209 merged (`tracker::hit` became `wire_hit`, and the bridge type `kalman::wire_hit` became
  `located_hit`); the time windows library `sand_tracker_time_windows` with `in_half_open_interval` and
  `in_closed_interval`, linked privately by the seed and finding libraries; the unused and test-only members removed
  with their tests (`state::charge()`, `state::direction_cosines()`, `momentum()`, `propagation_result::path_length`,
  `session::wire_time()`, `session::has_material()`, `engine::material()`, `station_material_budget::layers()`,
  `seed_finder::counters()`, the settings struct, `check()` and `configuration()` of the track finder); the named
  accessors `x()`, `y()`, `tx()`, `ty()`, `qop()`, `t()` and `position()` of `kalman::state`; `s_kappa`,
  `s_min_measurements` and `check_common_settings()` written once; tests of the contracts of `energy_loss_sign()`,
  `add_component()`, `to_tracker_status()` and the stored state; `seeding_utilities` split into `seeding/utilities/`;
  `track::reason` renamed `status_reason` (a change of the file format, declared); the chain tests in framework
  group 500 (504-506, 509-514). Outputs identical apart from the declared changes. The departures from the plan:
  - the track finder reads and checks the key `algorithm` but keeps no member for it: it has one value and selects
    nothing;
  - `s_min_measurements` also gives the lower bound of `min_wires` in the checks of the finding library;
  - the shared check of the validations is `validation::check_common_settings()`, next to `check(reconstructable_cut)`;
  - the capacity check of `add_component()` was already tested on the energy-loss mixture: the test adds the mixture
    of material effects;
  - the random seeds of the renumbered jobs keep their old values (410, 412, 414), so that their samples stay the same;
  - `sandreco_add_complex_data` installs an exported header in its subfolder (`seeding/utilities/`);
  - the dictionaries have no read rule from `reason` to `status_reason`: a file with tracks written before 7b reads
    with `status_reason` empty.
- **Reduction of types** (done, between 7b and 7c): the enum `algorithm_kind` of the track finder removed (the key
  `algorithm` is read as before); the one-member `build_counters` of the seeding replaced by the count `quality_failed`;
  the crossing interval of a `located_hit` held as a `sand::reco::timerange`; one `validation::state_comparison` for
  fitted states, seeds and hypothesis summaries (`seed_comparison` removed); the truth of a particle common to the two
  validations in the validation library (`validation::particle_info`, `make_particle_info()`), each module deriving its
  own struct from it. The sandreco types keep no ROOT class version, by decision: ROOT tells the layouts apart by their
  checksum, and a change of the file format is declared in the commit and the merge request (comment of
  `track::state_index`). Two additions: `make_hit()` became a private static member function of the hit builder (its
  standalone test removed: the hit is checked against a calculation by hand by framework test 504, `crossing_time()` by
  `kalman_filter`); rule 10 applied to the functions used only in their own file and in tests (`order_seeds`,
  `used_fraction`, `assigned_hits`, `distinct_wires`, `judge`, `prune_and_refit` and `verdict` in `finding.cpp`;
  `in_distance_gate`, `build_road`, `road` and `road_stop` in `road_daf.cpp`), tested through `find_tracks()` and
  `road_daf()`, and `implicit_midpoint_energy()` removed, its tests through `detail::midpoint_iteration()`. A second
  pass (base 19856421): `energy_loss` and `ionisation_energy_loss()` removed, the callers call `bethe_bloch()` for the
  rate and `bohr_energy_variance()` for the variance; `midpoint_status` and `midpoint_solution` removed,
  `detail::midpoint_iteration()` returns the energy if the iteration converged (`std::optional<double>`);
  `seed_quality_status` removed, `ok()` of `seed_quality_result` is an empty reason; `wire_lookup` removed,
  `seed_quality()` takes the located hits of the seed, one per key and in its order (the triplet seeder has them; the
  overload with the geometry builds them); `accepted_track` removed, `find_tracks()` returns the candidates (the tracks
  of each iteration are counted in `finder_counters::accepted`); `row_t` removed, the same type as `vector_t`;
  `triplet_config` removed, its members and checks in `triplet_settings` and `check(triplet_settings)`, in the same
  order and with the same messages; rule 10 in the triplet seeder: `make_triplets()` and `triplet` in the unnamed
  namespace of `triplet_seeding.cpp`, `circle_state()` in `detail` with its test (the exception of rule 10 extended to
  it). Outputs identical. Kept, with their reason:
  - `kalman::track`, `site`, `measurement_candidate`, `fit_direction` and `daf_status` next to `tracker::track` and its
    `fit_status`: the core knows no tracker type (layer 2), the tracker ones are the file format, the bridge converts;
  - `daf_outcome`, `seed_quality_result`, `seeding::fit_result`: three libraries, three payloads (none; chi2 and ndf; a
    fitted state with its ambiguity);
  - `timed_hit`: the adapter that `reco::timeslicer` needs (`t()`), not a second hit type;
  - `finding::window_hits`: the located hits of a window with the index of their store positions;
  - `propagation_result`, `update_result`, `filter_step`, `energy_loss_component`, `material_component`,
    `material_effects`: each has several members that its callers read;
  - `point_config`, `fit_config`: the arguments of public functions of the seeding utilities, each with its `check()`;
  - `tracker_ideal_tracks::direction_rule`: three values, one of them not a `fit_direction`;
  - `station_material_budget`: the material budget of the tracker for the engine, built from geoinfo and the material
    table;
  - `track_class`, `tail_scale`, `target_material`, `end_volume`: enums with several values, each used;
  - the `particle_row`, `track_row`, `seed_row` and `pair_row` of the validations: ntuple layouts, a file format;
  - the structs local to one file (`state_parameter`, the layout table of the track conversion; `fit_inputs`,
    `material_kind`, `site_digits`, `candidate`, `evaluation`): not public.
- **Headers and libraries** (done, between the reduction of types and 7c; rules 11 and 12): the Kalman core and the
  bridge in the folder and the target of the engine (`kalman_engine/kalman`, `kalman_engine/kalman_bridge`), with the
  ctest `kalman_core_includes` on the includes of the core; `filter.hpp` and `station_material.hpp` not installed;
  `finding` and `road_daf` in the folder of the track finder module, `sand_tracker_finding` removed; the installed
  headers of the seeding reduced to `seed_builder.hpp` and `seed_fit_interface.hpp` (the settings of the seeder behind
  a `std::unique_ptr`); `in_half_open_interval` and `in_closed_interval` in the unnamed namespaces of
  `triplet_seeding.cpp` and `road_daf.cpp`, `timed_hit` and `time_ordered_hits` in that of `time_windows.cpp`;
  `energy_loss` in the track validation module; the global `sand::tracker::validation::truth_comparison`, library
  `sand_tracker_validation_truth_comparison` (formerly `sand_tracker_validation`), with `min_purity` (moved from the
  two modules to `globals`, a change of the job files) and the registry of the output paths. Outputs identical. The
  known exceptions to rule 12 are in section "Rules".
- **7c** (done): the four modules renamed, with their targets, libraries, source files, keys and messages:
  `sand::tracker::hit_builder` (`sand_tracker_hit_builder`), `track_finder` (`sand_tracker_track_finder`),
  `ideal_tracks` (`sand_tracker_ideal_tracks`) and `track_validation` (`sand_tracker_track_validation`, files
  `track_validation*.hpp/.cpp`); every job of the repository updated; the framework jobs keep their file names,
  numbers, random seeds and output file names. The tests named after an old class renamed with it
  (`track_finder_config`, `ideal_tracks_config`, `track_validation`, the executable `track_validation_output` of
  `509_tracker_validation_output`, the check module `sand::test::track_finder_check` of job 514) and two after what
  they test (`seeding_utilities`, the folder `seeding/utilities/`; `validation_truth_comparison`, the library of the
  global). Before the renames: the check that made the validation modules fail on a leftover `min_purity` removed
  (the key is now ignored there, like any key a module does not read; the global still rejects unknown keys), and the
  standalone test `seed_builder_selection` of the triplet selection through `seed_builder::build()`, on hits computed
  from known tracks on the wires of the test geometry. Outputs identical.

### Issue 210: one global per job

The global `sand::tracker::kalman::engine` held the field, the calibration, the material and the settings of the
Kalman filter. The first piece of the new design gives each of them its own place, without changing the results:

- **Field**: `sand::geoinfo::field()` alone; `field_probe` removed, the functions take a `const sand::magnetic_field&`.
- **Calibration**: `sand::tracker::tracker_calibration`, the constants of each wire (`wire_calibration`). It replaces
  the block `calibration` of the engine, `reco_calibration` and `drift_model`. `crossing_time()` is written in
  `make_hit()`, its only user.
- **Material**: `sand::tracker::tracker_material`, which offers a `sand::material_model`. It replaces the block
  `material_model` of the engine. One class, `sand::material_map`, a sorted list of layers, replaces
  `station_material_budget` and `fixed_material_budget`; `material_probe` is removed. The type `"none"` is a map
  without layers.
- **Particle**: `sand::particle`, with its PDG code, instead of `particle_hypothesis`; `hypothesis_from_pdg()` is
  removed, and `sand::particle_table::at()` rejects an unknown code. The Kalman filter rejects electrons by their code.
- **State**: `sand::tracker::state`, in `include/tracker/state.h`, is the former `kalman::state`; the names of its
  components are inside the type (`state::X`). Its direction of motion along z is a type, `z_direction`, not an `int`.
  ROOT can store it (ctest `tracker_state_storage`).
- **Formulas**: plain functions, one file per concept, in `src/data/tracker/tracker_kalman/`, out of the library of the
  engine. The check of the includes of the core, `kalman_core_includes`, is removed. `expected_tdc()` and
  `expected_distance()` were `wire_time()` and `wire_position()`; `update()` takes a `measurement`, a value with its
  variance, and returns the state.
- **Wire**: the formulas take the wire of geoinfo; `wire_geometry` and `to_wire_geometry()` are removed. A candidate of
  the fit has the constants of its own wire, so the t0 and the time error can differ from wire to wire.
- **Session**: removed. The modules take field, material and settings from the globals and pass them to the functions,
  in a `propagation_setup` or a `fit_setup`. The engine has only `max_step` and the block `daf`; the largest slope is
  the constant `s_max_slope`.

## Open items

None.

**Closed: the planes issue.** The planes come from geoinfo
([geoinfo_tracker_stations.md](../geoinfo_tracker_stations.md)), in two parts:

- issue 205, on main: the planes of each station with one tolerance (a plane is the wires of a station at one z), and
  the guarantee that every wire lies in a plane at constant z, both ends at the same z within that tolerance;
- phase-3 step 2: the guarantees that the planes are in order along z over all the stations, which the track finder
  checked, and that every wire has a length, which the Kalman core and the track conversion checked.

geoinfo stops the construction of the geometry when one of them does not hold. They replace the checks that
the Kalman core made on each wire, now preconditions of the core, like "the candidates of a site lie on the plane of the
site" for the DAF. Wires in planes perpendicular to the beam are one of the three geometry hypotheses of the plan.
