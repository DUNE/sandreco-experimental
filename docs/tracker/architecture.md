# Tracker: architecture of the chain

This page is the target design of the tracker chain: the layers, the libraries and modules of each layer, the
purpose of each file, and the order in which the code moves there. Each step of the move is checked bit for bit, and
a reviewer can check every file against this page.

The page describes where the code is going, not where it is. The current code is described in
[pattern_recognition.md](pattern_recognition.md), [configuration.md](configuration.md),
[validation.md](validation.md) and the [Kalman pages](../kalman/README.md). The facts about the current code quoted
here (files, lines, duplicates) come from the inventory of issue 204 (phase 1). Names marked **proposed** are
proposals of this page, to be confirmed; they are listed again in section "Open items".

The chain is: spill slicer, hit builder, seed finder, track finder, and the validation (track validation, seed
validation, ideal tracks). The clustering module (`sand_tracker_clustering`) is outside the chain and is not
covered here.

## Rules

These rules hold for every file of the chain.

1. **Layers.** Each layer uses only the layers below it. No module depends on another module. No library depends on
   a module.
2. **Every file has a purpose.** One recognisable concept per file, named after it. No file created only to hold
   leftover code, no file mixing unrelated code, no concept split across files without reason.
3. **Validation is separate from reconstruction.** Everything used only for validation or studies lives under
   validation, in its folders and its targets.
4. **One source for every piece of information.** One measurement model, one geometry convention, one definition of
   each value or tolerance. No duplicated formulas.
5. **No reinvented tools.** Use the types of `include/common/sand.h` first (`pos_3d`, `dir_3d`, …), then ROOT,
   before writing anything by hand.
6. **Configuration** (issue 193, [configuration.md](configuration.md)):
   - no defaults in the code; members start at NaN or a sentinel;
   - modules read their keys with `cfg.at`;
   - the checks run once, by the owner of the settings, at configuration. Library functions state their
     preconditions and do not re-check them on every call;
   - the reference values, with unit and justification, live in the Doxygen Configuration table of each module or
     global.
7. **Errors.** One exception type for configuration errors: `std::invalid_argument` through `UFW_EXCEPT`. The globals
   (fit service, seed service) put their own name in their messages, because ufw names only modules. Per-track
   failures are returned as a status. Messages are built with fmt.
8. **Contracts.** Every public class and function has its contract in the Doxygen of its header: what it takes,
   what it returns, what it guarantees, when it fails. Every contract has at least one test.
9. **YAGNI.** No code without a current user. Code used only by its own tests is removed, unless it tests the file
   format. The one exception is an extension point for a decided next step: code that exists so that a step already
   in the plan can plug in is kept, with a comment naming that step. Examples are the algorithm step of the track
   finder for 18b, and what the conformal seeder of step 36 will reuse. This holds only for steps already in the
   plan, not for possible future needs.

## Layers

Each layer uses only the layers below it. The arrows point from a user to what it uses. Layer 1, geometry, is
`sand_geoinfo` on main; the drift digitizations, the field and the material are below the chain and appear only
as dependencies.

```mermaid
flowchart BT
    subgraph L0 [0 Tracker types and base libraries]
        TYPES["include/tracker: digi, hit, seed, track"]
        TW["sand_tracker_time_windows (proposed)"]
        SET["sand_tracker_settings (proposed)"]
    end
    subgraph L1 [1 Geometry]
        GEO["sand_geoinfo tracker_info: stations along z, views, places, planes"]
    end
    subgraph L2 [2 Kalman core]
        CORE["sand_tracker_kalman: measurement model, propagation, material, filter, DAF, session"]
    end
    subgraph L3 [3 Bridge]
        ENG["sand_tracker_kalman_engine: fit service"]
        BR["sand_tracker_kalman_bridge (proposed): conversions, geometry for the Kalman"]
    end
    subgraph L4 [4 Seeding]
        SEED["sand_tracker_seeding: utilities, triplets, seed service, seed fit interface"]
    end
    subgraph L5 [5 Track finding]
        FIND["sand_tracker_finding: finding, road DAF"]
    end
    subgraph L6 [6 Modules]
        MOD["spill_slicer, hit_builder, seed_finder, track_finder"]
    end
    subgraph L7 [7 Validation]
        MC["sand_tracker_mc_truth"]
        VAL["sand_tracker_validation: metrics, statistics, output files"]
        VMOD["track_validation, seed_validation, ideal_tracks"]
    end
    TW --> TYPES
    CORE --> GEO
    ENG --> CORE
    ENG --> GEO
    BR --> CORE
    BR --> GEO
    BR --> TYPES
    SEED --> BR
    SEED --> TW
    SEED --> SET
    FIND --> BR
    FIND --> SET
    FIND --> TW
    MOD --> FIND
    MOD --> SEED
    MOD --> ENG
    MOD --> TW
    MC --> GEO
    MC --> TYPES
    VAL --> BR
    VAL --> MC
    VMOD --> VAL
    VMOD --> MC
    VMOD --> ENG
    VMOD --> SEED
```

GitLab renders the diagram. The Doxygen pages show its source, which reads as a list of layers and dependencies. The
core uses only a tolerance of the geometry layer, not the library: see section "Layer 2: Kalman core".

Targets and folders, bottom to top:

| Layer | Target | Kind | Folder |
|---|---|---|---|
| 0 | tracker types | header only, no target | `include/tracker` |
| 0 | `sand_tracker_time_windows` (proposed) | library | `src/data/tracker/time_windows` (proposed) |
| 0 | `sand_tracker_settings` (proposed) | library | `src/data/tracker/settings` (proposed) |
| 1 | `sand_geoinfo` (`tracker_info`) | library, on main | `src/data/common/geoinfo` |
| 2 | `sand_tracker_kalman` | library | `src/data/tracker/kalman` |
| 3 | `sand_tracker_kalman_engine` | library | `src/data/tracker/kalman_engine` (proposed) |
| 3 | `sand_tracker_kalman_bridge` (proposed) | library | `src/data/tracker/kalman_bridge` (proposed) |
| 4 | `sand_tracker_seeding` | library | `src/data/tracker/seeding` |
| 5 | `sand_tracker_finding` (proposed) | library | `src/data/tracker/finding` (proposed) |
| 6 | `sand_tracker_spill_slicer`, `sand_tracker_hit_builder`, `sand_tracker_seed_finder`, `sand_tracker_track_finder` | modules | `src/processes/tracker/<module>` |
| 7 | `sand_tracker_mc_truth` | library | `src/data/tracker/validation/mc_truth` (proposed) |
| 7 | `sand_tracker_validation` (proposed) | library | `src/data/tracker/validation` (proposed) |
| 7 | `sand_tracker_track_validation`, `sand_tracker_seed_validation`, `sand_tracker_ideal_tracks` | modules | `src/processes/tracker/validation/<module>` (proposed) |

**Library and class names go together.** ufw looks for the library of a module or global as `lib` followed by the
class name with `::` replaced by `_` (for example `libsand_tracker_hit_builder.so` for `sand::tracker::hit_builder`).
It scans every library of its search path only when that file is missing. So:

- the fit service keeps its class `sand::tracker::kalman::engine`, its key in `globals` and therefore its library
  name `sand_tracker_kalman_engine`;
- a module target named `sand_tracker_<module>` means the class `sand::tracker::<module>`. Four modules change
  their class and so their key in the job configurations: `tracker_hit_builder` becomes `hit_builder`,
  `tracker_track_finder` becomes `track_finder`, `tracker_ideal_tracks` becomes `ideal_tracks` and
  `tracker_validation` becomes `track_validation` (proposed: the module is called "track validation" here). This
  is a declared change of every job configuration that runs them (section "Phase-3 steps", step 7).

### Layer 0: tracker types and base libraries

**Tracker types** (`include/tracker`, header only). Data types only: no algorithm, no error reporting beyond the
checks of the file format.

| File | Purpose |
|---|---|
| `digi.h` | The drift digit of a wire |
| `hit.h` | A hit: a digit with its wire, its crossing-time interval and its maximum drift radius, in the shared store `tracker_hits_store` |
| `seed.h` | A seed: a state at a z, its covariance and the keys of its hits |
| `track.h` | The fitted track of the file format: sites, hits on the track, fit summaries per hypothesis; `validate()` checks the format |

The time windows themselves are `sand::reco::timeranges` (`include/common/timerange.h`). `time_windows.h` holds no
data type of its own (only the adapter `timed_hit` and two algorithms), so it leaves `include/tracker` as a whole.
`cluster.h` belongs to the clustering module, outside the chain.

**Time windows library** (`sand_tracker_time_windows`, proposed; namespace `sand::tracker`). The algorithms on hits
and windows, used by the spill slicer, the seed finder and the track finder.

| File | Purpose |
|---|---|
| `timed_hit.hpp/.cpp` (proposed) | A time-ordered reference to a hit of the store (`timed_hit`) and the time order of the store (`time_ordered_hits`) |
| `time_windows.hpp/.cpp` | The windows of a store (`make_time_windows`, today a header of the spill slicer folder), the hits of each window (`hits_per_window`), and the two time tests: a time in a window (half-open, today `seeding::time_in_window`) and a time in the crossing interval of a hit (closed, today `finding::in_time_gate`), written next to each other from one form (inventory D5) |

**Settings library** (`sand_tracker_settings`, proposed; namespace `sand::tracker`). The parts of rules 6 and 7
that every owner of settings uses. Today they are written once per library or module (inventory D10, D11, D12).

| File | Purpose |
|---|---|
| `sentinels.hpp` (proposed) | The "not set" values: NaN for numbers, the unset integer and count |
| `settings_check.hpp/.cpp` (proposed) | The range checks of a setting (number in a range, integer above a bound, first problem of a list), returning the reason |
| `json_settings.hpp/.cpp` (proposed) | Reading a key of a configuration block with its type check, throwing `std::invalid_argument` with the name of the owner and the dotted key |

Both base libraries are proposals: the decisions put the algorithms of the time windows in "a small library" without
naming it, and require one definition of the sentinels, checks and readers without saying where it lives.

### Layer 1: geometry

`sand_geoinfo` (`tracker_info`) is the reference convention for the tracker geometry
([geoinfo_tracker_stations.md](../geoinfo_tracker_stations.md)): station IDs, stations along z, views and the place
of each wire (issue 203). The planes, with one tolerance, are added by a separate level-1 issue before phase-3 step 2.

The rest of the chain follows this convention and has no geometry definition of its own. These go:

| Today | Inventory | Replaced by |
|---|---|---|
| `seeding::station_layout` (stations by mean wire z, views by unfolded angle) and `seeding::wire_place` | 3.4, D16 | `stations_along_z()`, `views()`, `place()` |
| the planes of the track finder (layout station plus z within `kalman::s_wire_plane_tolerance`) | 3.4, D17 | the planes of geoinfo |
| the site grouping of the ideal tracks (consecutive z within `mc_truth::s_plane_tolerance`) | 3.4, D17 | the planes of geoinfo |
| `mc_truth::wire_planes` (distinct z within 1e-6 mm) | 3.4, D17 | the planes of geoinfo |
| `s_plane_tolerance` of the DAF (1e-3 mm) | D9 | the plane tolerance of geoinfo |
| the station index by position in `stations()` in both validations | 3.6 | `place().station_index` (along z) |

On the three geometries compared in the inventory (drift v2026.03.06, the drift and STT test geometries),
`station_layout` and `place()` agree wire by wire, so step 2 can be checked bit for bit.

### Layer 2: Kalman core

Target `sand_tracker_kalman`, folder `src/data/tracker/kalman`, namespace `sand::tracker::kalman`. It knows
states, wires, the field, the material and the fit; it does not know the tracker types or `sand_geoinfo`.

It owns the only measurement model: the wire time model and its inverses (earliest crossing time, drift radius from
a time, the side), the wire normal and the measurement variance. Every current copy (inventory D1, D2, D3) calls
these. Its interfaces use `pos_3d` and `dir_3d`. The RK4 inner loop may keep components inside if a timing
measurement justifies it. `daf_fit` and `propagate` no longer re-check their configurations on every call: their
preconditions are stated in their headers, and the owner (the fit service) checks them at configuration.

The DAF uses the plane tolerance of geoinfo. The core includes the header that defines it and does not link
`sand_geoinfo`, which would bring the geometry library and its dependencies into the core (proposed; the planes
issue decides the header).

| File | Purpose |
|---|---|
| `state.hpp` | The 6-parameter state (x, y, tx, ty, t, q/p at z) and its covariance |
| `particle.hpp` | Mass and charge of the hypothesis of a fit |
| `measurement.hpp/.cpp` | The measurement model: the geometry of a wire (`wire_geometry`, ends as `pos_3d`, the normal), the calibration (`reco_calibration`), the predictions (`wire_position`, `wire_distance`, `wire_time`) and their inverses (`crossing_time`, moved from the engine, the drift radius from a time, the side) and the measurement variance |
| `propagator.hpp/.cpp` | RK4 propagation of the state and its Jacobian in the field, with the material steps |
| `material.hpp/.cpp` | Material effects: multiple scattering, energy loss and its models, mixtures. `fixed_capacity_vector` is replaced by `boost::container::static_vector`, see below |
| `filter.hpp/.cpp` | Kalman update (Joseph form) and RTS smoother |
| `track.hpp` | The input and result of a fit: sites, candidates, `daf_result` |
| `daf.hpp/.cpp` | The deterministic annealing filter; the positive-definite check uses ROOT (`ROOT::Math::CholeskyDecomp`) |
| `session.hpp/.cpp` | A bound bundle of field probe, material probe, calibration and settings, with the calls a user needs |

`boost::container::static_vector` is available in the build: the development image has the Boost headers (1.75),
which the tests already need. Boost is
declared today only for the tests (`find_package` in `tools/cmake/standalone_test.cmake`), although `sand_geoinfo`
already includes a header-only Boost library (`ecal_info.cpp`). The replacement declares the Boost headers for
`sand_tracker_kalman`. `material.hpp` is a public header, so its users need the Boost headers too, as the
image provides them. The hand-written container then goes.

### Layer 3: bridge between the tracker types and the Kalman

Today one library, `sand_tracker_kalman_engine`. It becomes two (proposed), so that a user links only the role it
uses: the seed library and the validation need the conversions and the wire geometry, not the fit service.

**Fit service** (`sand_tracker_kalman_engine`, folder `src/data/tracker/kalman_engine`, proposed; namespace
`sand::tracker::kalman`). The library keeps its name because it holds the global `sand::tracker::kalman::engine`,
whose class and key in `globals` are kept.

| File | Purpose |
|---|---|
| `engine.hpp/.cpp` | The `engine` global: reads and checks the calibration, propagator, DAF and material settings once, and makes sessions |
| `station_material.hpp/.cpp` | The material budget of the tracker stations, from geoinfo (`station_material_budget`) |

**Conversions and geometry for the Kalman** (`sand_tracker_kalman_bridge`, folder `src/data/tracker/kalman_bridge`,
proposed; namespace `sand::tracker::kalman`).

| File | Purpose |
|---|---|
| `track_conversion.hpp/.cpp` | A fit as a file track (`to_tracker_track`), the enums (direction, status, side) and the one copy of state and covariance between the two layouts, today written four times (track_conversion.cpp:241, 366, 380, 393) |
| `hypothesis_summary.hpp/.cpp` (proposed) | The composition of the summary of a fit for one hypothesis (`add_hypothesis_fit`) |
| `hypothesis.hpp/.cpp` | The hypothesis of a PDG code (`hypothesis_from_pdg`) and the one decision "this is an electron" (`is_electron`, proposed), today in seven places (inventory D7) |
| `kalman_wire.hpp/.cpp` (proposed) | The wire of geoinfo as a Kalman wire (`to_wire_geometry`), and one type for a hit with its wire and its place in the geometry (`wire_hit`, proposed), which replaces `seeding::seed_hit` and `finding::finder_hit` |

Moved out of today's engine library: `seed_quality` and the seed state conversions go to the seed library
(section "Layer 4: seeding"); `crossing_time` goes to the core (it is an inverse of the time model); `make_hit` goes
to the hit builder module, its only user. `tracker_hit.hpp/.cpp` disappears.

### Layer 4: seeding

Target `sand_tracker_seeding`, folder `src/data/tracker/seeding`, namespace `sand::tracker::seeding`. The
utilities, the triplet seeder and the seed service, as today, but on geoinfo, with the vectors of
`include/common/sand.h` and no hand-written dot or cross product. It uses the bridge (`sand_tracker_kalman_bridge`)
only for what it uses: the wire geometry, `wire_hit` and the state copy. It does not link the fit service.

| File | Purpose |
|---|---|
| `wire_groups.hpp/.cpp` (proposed) | Groups of hits of adjacent wires of one view (`wire_group`, `make_groups`) |
| `station_points.hpp/.cpp` (proposed) | Points of a station from the groups of two or three views, with their covariance (`station_point`, `point_config`) |
| `bending_frame.hpp/.cpp` (proposed) | The frame of the field: its direction and the bending plane, as `dir_3d` |
| `seed_time_fit.hpp/.cpp` (proposed) | The time fit of a seed through its wires (`fit_config`, `fit_seed`) |
| `triplet_seeding.hpp/.cpp` | The triplet seeder: three stations, the circle in the bending plane, the seed state (`triplet_config`, `triplet_settings`, `build_triplet_seeds`) |
| `seed_builder.hpp/.cpp` | The seed service, a ufw global: reads and checks the seeding settings once and builds the seeds of a window |
| `seed_fit_interface.hpp/.cpp` | How a seed enters the fit: the seed state conversions (`to_kalman_state(seed)`, `set_seed_state`), `seed_quality` with its result and status, the wire lookup it takes, and `s_seed_time_hypothesis` |

`seeding_utilities.hpp/.cpp` is split into the first four files (proposed), following rule 2. Today it holds the
layout, the groups, the points, the bending frame, the time fit, the check helpers and the sentinels (inventory
M4). The layout goes to geoinfo, and the check helpers and sentinels go to the settings library.

`seed_fit_interface` is a set of free functions and a result type, not an abstract class. Its header comment says
so, and so does the section "Glossary". The conformal seeder of step 36 is a second seeder: it reuses the
utilities and `seed_fit_interface`, and the comments of those files name step 36.

### Layer 5: track finding

Target `sand_tracker_finding` (proposed), folder `src/data/tracker/finding` (proposed), namespace
`sand::tracker::finding`. New library: today the code is inside the track finder module folder.

| File | Purpose |
|---|---|
| `finding.hpp/.cpp` | The iterations of the track finding over the seeds of a window: seed order, used hits, judging, pruning and refit, reseeding through a step given by the caller (`find_tracks`, `finder_config`) |
| `road_daf.hpp/.cpp` | The road of a seed, plane by plane with the distance and time gates, fitted with the DAF (`road_daf`, `road_config`) |

Each settings struct is checked in the file that defines it, as in the seed library: the checks of
`settings_check.cpp` move to `finding.cpp` and `road_daf.cpp`. The module reads `finder_config` and
`road_config` directly, with no field-by-field copy (inventory D18). The algorithm step that `find_tracks` calls is
the extension point of the combinatorial Kalman (18b), and its comment says so.

### Layer 6: modules

Thin modules: they read their configuration, call the libraries and write their data. Folder
`src/processes/tracker/<module>`, namespace `sand::tracker`.

| Module (target) | Files | Purpose |
|---|---|---|
| spill slicer (`sand_tracker_spill_slicer`) | `spill_slicer.hpp/.cpp` | Reads `margin` and `min_hits`, writes the time windows of the spill |
| hit builder (`sand_tracker_hit_builder`, class `hit_builder`) | `hit_builder.hpp/.cpp`, `make_hit.hpp/.cpp` (proposed) | Builds the store of hits from the digits; `make_hit` comes from the engine library |
| seed finder (`sand_tracker_seed_finder`) | `seed_finder.hpp/.cpp` | Calls the seed service on each window and writes the seeds |
| track finder (`sand_tracker_track_finder`, class `track_finder`) | `track_finder.hpp/.cpp` | Reads the finding settings, calls `find_tracks` on each window with the seeds and the reseeding of the seed service, writes the tracks |

### Layer 7: validation

Everything used only for validation: separate folders and targets, on the allow-list of the MC truth boundary
(`tests/code_rules/check_mc_truth_boundary.py`).

**MC truth** (`sand_tracker_mc_truth`, folder `src/data/tracker/validation/mc_truth`, proposed; the target keeps its
name). Truth per digit and per particle, the crossings of the planes of geoinfo and the true state on a plane.
`wire_planes` and `s_plane_tolerance` go (layer 1).

**Validation library** (`sand_tracker_validation`, folder `src/data/tracker/validation`, proposed; namespace
`sand::tracker::validation`). Today's `validation_metrics` and the code the two validation modules copy from each
other (inventory D13, D14). This removes the only module → module link.

| File | Purpose |
|---|---|
| `association.hpp/.cpp` (proposed) | Track to particle association, track classes, the reconstructable cut |
| `comparison.hpp/.cpp` (proposed) | Comparison of a fitted or seed state with the truth: residuals, pulls, side, hypothesis |
| `statistics.hpp/.cpp` (proposed) | Statistics of a sample for the summaries: core, quantiles (ROOT `TMath::Quantiles` where it gives the same values), tails, the JSON summary of a sample |
| `output_files.hpp/.cpp` (proposed) | The output paths of the validation modules: one registry of the paths in use, claimed at configuration, and the report of a write failure at the end of the job |

`validation_summary.py`, the script that tabulates the JSON summaries ([validation.md](validation.md)), moves to the
folder of the track validation module (proposed).

**Modules** (folder `src/processes/tracker/validation/<module>`, proposed):

| Module (target) | Files (proposed split by role) | Purpose |
|---|---|---|
| track validation (`sand_tracker_track_validation`, class `track_validation`) | `track_validation.hpp/.cpp` (configuration, events), `track_validation_trees.cpp` (trees), `track_validation_summary.cpp` (JSON summary) | Efficiency, purity, resolutions and pulls of the tracks |
| seed validation (`sand_tracker_seed_validation`) | `seed_validation.hpp/.cpp`, `seed_validation_trees.cpp`, `seed_validation_summary.cpp` | The same for the seeds; views of a seed from `views()` of geoinfo |
| ideal tracks (`sand_tracker_ideal_tracks`, class `ideal_tracks`) | `ideal_tracks.hpp/.cpp` | Tracks built and fitted from the MC truth, the reference of the validation |

The track validation keeps the number of stations with digits of a particle and no longer writes the
`stations_with_digits` branch.

## Glossary

One meaning per term, in the whole chain.

| Term | Meaning |
|---|---|
| station ID | The identifier of a station: the supermodule of the `geo_id` of its wires, stored in `station::daq_link`. Found with `get_station_by_ID()`. Not a position in any list |
| station index along z | The position of a station in `stations_along_z()` (by `station::z()`, the centre of the station box), upstream first; `place().station_index`, `index_along_z()`. The only station numbering of the chain besides the ID |
| view, view index | The wires of a station with the same direction, antiparallel wires included (angle folded into [-pi/2, pi/2)); the index is the position in `views()` of the station, by angle: U, X, V on the drift geometry. Local to its station |
| plane | The wires of a station at one z, within the one plane tolerance of geoinfo (proposed definition; decided by the planes issue). A site of a fit is on a plane |
| wire place | `tracker_info::wire_place`: station index along z, view index, wire index (the running identifier of the wire, 0 to `wire_count() - 1`, counted along z) |
| site | Kalman: a z where the fit has measurements, with its candidates |
| candidate | Kalman: one possible measurement of a site, a wire with its TDC and a side (+1 or -1); a digit gives two candidates, one per side. The DAF gives each a weight |
| seed | A starting state for the fit (position, direction, time, q/p at a z) with its covariance and the keys of its hits |
| seed fit interface | How a seed enters the fit: free functions (state conversions, `seed_quality`) and a result type, in `seed_fit_interface.hpp`. Not an abstract class: every seeder fills a `seed`, and the fit takes it through these functions |
| track | The fitted track of the file format (`sand::tracker::track`): sites, hits on the track and a summary per hypothesis |
| hypothesis | The particle assumed by a fit (PDG code, mass, charge), from `hypothesis_from_pdg`; electrons are not a fit hypothesis |
| fit service | The `engine` global: the fit settings and the sessions |
| seed service | The `seed_builder` global: the seeding settings and the seeds of a window |

## From today to the target

Every file and main type of the inventory (section 1), and where it goes. "Removed" gives the reason.

### Tracker types

| Today | Target |
|---|---|
| `include/tracker/digi.h` | unchanged |
| `include/tracker/hit.h` | unchanged; `hit::no_digit` removed (no user); `hit::max_radius()` removed (a second name of `width()`, used only by tests) |
| `include/tracker/seed.h` | unchanged |
| `include/tracker/track.h` | unchanged; `validate()` kept: it checks the file format |
| `include/tracker/time_windows.h`: `timed_hit`, `time_ordered_hits` | time windows library, `timed_hit.hpp/.cpp` |
| `include/tracker/time_windows.h`: `hits_per_window` | time windows library, `time_windows.hpp/.cpp` |
| `include/tracker/cluster.h` | unchanged, outside the chain |

### Kalman core (`src/data/tracker/kalman`)

| Today | Target |
|---|---|
| `state.hpp` | core; `state::charge()`, `state::direction_cosines()` removed (no user); `momentum(state, hyp)` removed (used only by a test of the DAF) |
| `particle.hpp` | core, unchanged |
| `propagator.hpp/.cpp` | core; field as `dir_3d` at the interface; no per-call settings check; `propagation_result::path_length` removed (computed, used by nobody) |
| `material.hpp/.cpp` | core; `fixed_capacity_vector` replaced by `boost::container::static_vector` |
| `measurement.hpp/.cpp` | core; ends as `pos_3d`; gains the inverses, the normal and the variance |
| `filter.hpp/.cpp` | core, unchanged |
| `track.hpp` | core, unchanged |
| `daf.hpp/.cpp` | core; ROOT Cholesky; geoinfo plane tolerance; no per-call settings check; variance from the model |
| `session.hpp/.cpp` | core; `session::wire_time` removed (used only by tests) |

### Engine library (`src/data/tracker/kalman`, target `sand_tracker_kalman_engine`)

| Today | Target |
|---|---|
| `engine.hpp/.cpp` | fit service, `kalman_engine/engine.hpp/.cpp`; its JSON helpers (engine.cpp:21–125) replaced by the settings library; errors as `std::invalid_argument` |
| `station_material.hpp/.cpp` | fit service, `kalman_engine/station_material.hpp/.cpp` |
| `hypothesis.hpp/.cpp` | bridge, with `is_electron` |
| `tracker_hit.hpp/.cpp`: `crossing_time` | core, `measurement.hpp/.cpp` |
| `tracker_hit.hpp/.cpp`: `make_hit` | hit builder module, `make_hit.hpp/.cpp` |
| `track_conversion`: `to_tracker_track` ×2, `to_tracker_direction`, `to_tracker_status`, layout checks | bridge, `track_conversion.hpp/.cpp`, with one state copy |
| `track_conversion`: `add_hypothesis_fit` and the summary composition | bridge, `hypothesis_summary.hpp/.cpp` |
| `track_conversion`: `to_wire_geometry` | bridge, `kalman_wire.hpp/.cpp` |
| `track_conversion`: `to_kalman_state(seed)`, `set_seed_state`, `seed_quality` ×2, `seed_quality_result`, `seed_quality_status`, `wire_lookup`, `s_seed_time_hypothesis` | seeding, `seed_fit_interface.hpp/.cpp` |
| `track_conversion`: `to_kalman_track` ×2, `refit_weights`, `to_kalman_state(track, site)`, `to_kalman_direction` | removed: the refit-from-file path has no user besides tests; test 405 keeps the write and read check of the format, without the refit |

### Seeding (`src/data/tracker/seeding`)

| Today | Target |
|---|---|
| `seeding_utilities`: `station_layout`, `wire_place` | removed: geoinfo `stations_along_z()`, `views()`, `place()` |
| `seeding_utilities`: `seed_hit` | removed: bridge `wire_hit` |
| `seeding_utilities`: `wire_group`, `make_groups` | `wire_groups.hpp/.cpp` |
| `seeding_utilities`: `station_point`, `point_config`, `make_station_points` | `station_points.hpp/.cpp` |
| `seeding_utilities`: `bending_frame`, `make_bending_frame` | `bending_frame.hpp/.cpp`, on `dir_3d` |
| `seeding_utilities`: `fit_config`, `fit_seed` | `seed_time_fit.hpp/.cpp` |
| `seeding_utilities`: `time_in_window` | time windows library |
| `seeding_utilities`: `dot`, `cross` | removed: `dir_3d::Dot`, `dir_3d::Cross` |
| `seeding_utilities`: `detail::number`, `integer`, `first`, sentinels | settings library |
| `triplet_seeding.hpp/.cpp` | unchanged role; on geoinfo places and `dir_3d`; its `dot`, `cross` removed |
| `seed_builder.hpp/.cpp` | unchanged role; `layout()` removed; reads with the settings library |

### MC truth (`src/data/tracker/mc_truth`)

| Today | Target |
|---|---|
| `mc_truth.hpp/.cpp` | `src/data/tracker/validation/mc_truth`; `wire_planes`, `s_plane_tolerance` removed (geoinfo planes) |
| `README.md` | moves with it |

### Modules (`src/processes/tracker`)

| Today | Target |
|---|---|
| `hit_builder/tracker_hit_builder.hpp/.cpp` (`tracker_hit_builder`) | `hit_builder/hit_builder.hpp/.cpp` (`hit_builder`), with `make_hit` |
| `spill_slicer/spill_slicer.hpp/.cpp` | unchanged role; the range checks stay here only |
| `spill_slicer/make_time_windows.hpp` | time windows library, `time_windows.hpp/.cpp`; its per-call range checks removed (the spill slicer checks at configuration) |
| `seed_finder/seed_finder.hpp/.cpp` | unchanged role; `counters()` removed (no user); stale "default" text of its Doxygen fixed (inventory C9) |
| `track_finder/tracker_track_finder.hpp/.cpp` (`tracker_track_finder`) | `track_finder/track_finder.hpp/.cpp` (`track_finder`); `settings` and its copy into `finder_config` removed; planes from geoinfo |
| `track_finder/finding.hpp/.cpp` | finding library; `finder_hit` replaced by `wire_hit`; sentinels to the settings library |
| `track_finder/road_daf.hpp/.cpp` | finding library |
| `track_finder/settings_check.cpp` | removed: the checks move to `finding.cpp` and `road_daf.cpp`, the helpers to the settings library |
| `ideal_tracks/tracker_ideal_tracks.hpp/.cpp` (`tracker_ideal_tracks`) | `validation/ideal_tracks/ideal_tracks.hpp/.cpp` (`ideal_tracks`); sites from geoinfo planes |
| `validation/tracker_validation.hpp/.cpp` (`tracker_validation`) | `validation/track/` (`track_validation`), split by role; `stations_with_digits` branch removed |
| `validation/validation_metrics.hpp/.cpp` | validation library, `association` and `comparison` |
| `validation/validation_summary.py` | folder of the track validation module |
| `validation/seeds/seed_validation.hpp/.cpp` | `validation/seeds/`, split by role; `least_views` on geoinfo `views()` |
| the copies in both validations: `sample_summary`, `nan_to_null`, `normal_path`, `log_write_failure`, `claim_output` and its registry | validation library, `statistics` and `output_files` |
| `clustering/` | unchanged, outside the chain |

### Other removals and fixes

- Code used only by its own tests, kept only where it is the observable of a contract under test (proposed):
  `engine::material()`, `station_material_budget::layers()` and the read-back of the track finder settings
  (`configuration()`). These are how the configuration contracts are tested (rule 8). The other test-only items
  of the inventory (4.4) are removed, as listed above.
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
| 1. One measurement model in the core | The inverses of the wire time model, the wire normal and the measurement variance in `measurement.hpp`; `crossing_time` moved there; every copy (inventory D1, D2, D3) calls them | No formula of the time model, the normal or the variance outside `measurement.cpp`; outputs identical |
| 2. Geometry | After the planes issue is on main: `station_layout`, `wire_place`, the track finder planes, the ideal tracks grouping and `mc_truth::wire_planes` replaced by geoinfo; the DAF on the geoinfo tolerance; the validations on `place().station_index` | No geometry definition outside geoinfo; outputs identical (the inventory comparison shows the places agree) |
| 3. Split of the engine | Fit service and bridge as two libraries; `seed_fit_interface` in the seed library; `make_hit` in the hit builder; the seed library no longer links the fit service | Target graph as in section "Layers"; outputs identical |
| 4. Vectors | `pos_3d` and `dir_3d` instead of `std::array<double,3>` in the interfaces of the core and of seeding; no hand-written dot or cross; `atan2` of a wire replaced by `wire::angle()`; the RK4 inner loop keeps components only with a timing measurement; ROOT Cholesky; `boost::container::static_vector` (proposed: the hand-written tools of the core and of seeding go in this step) | No `std::array<double,3>` in a public interface of the chain; the timing measurement written in the commit; outputs identical |
| 5. Track-finding library | `finding` and `road_daf` in `sand_tracker_finding`; checks split by file; no settings copy; `wire_hit` instead of `finder_hit` | The track finder module only reads, calls and writes; outputs identical |
| 6. Validation separate | Validation library, MC truth under validation, ideal tracks moved, the two large files split by role, `stations_with_digits` branch removed | No module → module link; the one changed output (the removed branch) declared in the commit, all other outputs identical |
| 7. Uniform configuration and errors, cleanup | Settings library used by every owner; `std::invalid_argument` for every configuration error, including the `UFW_ASSERT` on the input store (inventory C12) and the "no field" of the seed service; messages with fmt; dead code removed; names (targets and classes of section "Layers", a declared change of the job configurations); contracts in the headers, each with a test; chain tests moved to framework group 500 | Every public function of the chain has its contract in its header and a test; the job configurations changed only in the renamed module keys; outputs otherwise identical |

## Open items

The names and details proposed by this page, to be decided:

| Item | Proposal |
|---|---|
| Time windows library | `sand_tracker_time_windows` in `src/data/tracker/time_windows`, files `timed_hit` and `time_windows` |
| Settings library | `sand_tracker_settings` in `src/data/tracker/settings`, files `sentinels`, `settings_check`, `json_settings` |
| Bridge | two libraries: `sand_tracker_kalman_engine` (name kept, folder `src/data/tracker/kalman_engine`) and `sand_tracker_kalman_bridge` (`src/data/tracker/kalman_bridge`); files `hypothesis_summary`, `kalman_wire` |
| Hit with its wire and place | `wire_hit` |
| Electron decision | `is_electron(pdg)` in the bridge `hypothesis.hpp` |
| Seed library files | `wire_groups`, `station_points`, `bending_frame`, `seed_time_fit`, from `seeding_utilities` |
| Finding library | `sand_tracker_finding` in `src/data/tracker/finding` (proposed in the decisions) |
| Validation library | `sand_tracker_validation` in `src/data/tracker/validation`, files `association`, `comparison`, `statistics`, `output_files` |
| MC truth folder | `src/data/tracker/validation/mc_truth`, target name kept |
| Validation modules | folders `src/processes/tracker/validation/{track,seeds,ideal_tracks}`; class `track_validation`; files split into configuration and events, trees, summary |
| Module classes | `hit_builder`, `track_finder`, `ideal_tracks`, `track_validation` (follow from the target names) |
| Hit builder | `make_hit.hpp/.cpp` in the module folder |
| Plane tolerance in the core | the core includes the geoinfo header that defines the tolerance, without linking `sand_geoinfo` |
| Accessors kept for tests | `engine::material()`, `station_material_budget::layers()`, the read-back of the track finder settings |
| Hand-written tools | removed in step 4 (core and seeding) and step 6 (validation quantiles) |

**The planes issue.** A separate level-1 issue adds the planes to geoinfo, with one tolerance, before phase-3 step 2.
It decides the definition of a plane (proposed in the section "Glossary": the wires of a station at one z) and
where the tolerance is defined. The tolerance must be usable by the Kalman core without linking `sand_geoinfo`.
