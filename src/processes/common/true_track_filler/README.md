# true_track_filler

Builds one `sand::mc::true_track` (`include/common/true_track.h`) per edep-sim trajectory, primaries and
secondaries, from the truth of the current context. Port of the per-particle truth of `sand tree` (sand-analyses,
`src/produce/tree.cpp`). One context is one entry of `EDepSimEvents`, that is one neutrino interaction.

Design choices and measurements (segments vs detectors, hits outside SAND, region roots) are in
[`docs/true_track.md`](../../../../docs/true_track.md).

## Data flow

```mermaid
flowchart TB
    subgraph edep_reader["edep_reader"]
        tree["trajectory tree
(every trajectory, depth first)"]
    end
    subgraph geo["root_tgeomanager + geoinfo"]
        nav["navigator: region of a point"]
        ids["tracker_info::id, ecal_info::id"]
    end
    subgraph filler["true_track_filler"]
        own["add_own_hits()"]
        fam["add_family_hits()"]
        make["make_true_track()"]
        fh["fill_from_hits()"]
        fs["fill_from_segments()"]
    end
    tree -->|"points"| make
    nav -->|"region of each segment"| make
    tree -->|"hits of the particle"| own
    ids -->|"layer, module of a hit"| own
    tree -->|"hits of the particle and descendants"| fam
    own --> fh
    fam --> fh
    make --> fs
    fh --> out["tracks
(sand::mc::true_tracks)"]
    fs --> out
```

## Configuration

None: the process has no parameters.

## Dependencies

| Type                     | Comment                                                                         |
|--------------------------|---------------------------------------------------------------------------------|
| `sand::edep_reader`      | Trajectories and hits of the context                                            |
| `sand::root_tgeomanager` | Geometry navigation: layer of each tracker and ECAL hit, region of each segment |
| `sand::geoinfo`          | Tracker and ECAL module and plane of a geometry path (tracker_info, ecal_info)  |

## Requirements

None: the process reads only complex data.

## Products

| Name     | Type                    | Comment                                                      |
|----------|-------------------------|--------------------------------------------------------------|
| `tracks` | `sand::mc::true_tracks` | One element per edep-sim trajectory, primaries and secondaries |

## The `true_track`

The geometric part has the interface of `sand::reco::track`: `begin()`, `end()`, segments filled with
`push(const segment&)`, one vector of typed hit keys per subdetector filled with `push(key)`, `length()`,
`for_each_hit()`, `for_each_segment()`, `accumulate_on_hits()` and `accumulate_on_segments()`. It stays private, so
that `end()` is always `begin()` plus the sum of the segments. The true quantities are public members, as in
`sand::grain::photon`: they are read in ROOT as simple branches (`true_tracks.pdg`, `true_tracks.n_ecal_layers`, ...).
Segments and hit keys are read with a loop over the vectors of each track. Units: mm, ns, MeV; a value that is not
defined is NaN; the uncertainties are 0, a Monte Carlo trajectory is exact.

A hit key is the id of the hit in the edep-sim event. It is resolved to the `EDEPHit` (`*key`) through the
`sand::edep_reader` of the current context, so only inside a ufw job: in a ROOT file it is a plain number.

### Getters

Methods of `true_track`. Those that read hits (`for_each_hit`, `accumulate_on_hits`) need the `sand::edep_reader`
of the current context, so they work only inside a ufw job; the others work on any track read back from a file, as
long as the sandreco dictionaries are loaded (C++, RDataFrame, PyROOT). `r` is a region, a `sand::subdetector_t`.

| Method                                  | Returns                         | Content                                                                                  |
|-----------------------------------------|---------------------------------|------------------------------------------------------------------------------------------|
| `begin()`                               | `vec_4d`                        | First trajectory point: vertex position [mm] and time [ns]                               |
| `end()`                                 | `vec_4d`                        | Last trajectory point: `begin()` plus the sum of the segments                            |
| `segments()`                            | `const std::vector<segment>&`   | Segments, in step order                                                                  |
| `tracker_hits()`                        | `const std::vector<tracker_truth_index>&` | Keys of the tracker hits of the particle itself, in push order                 |
| `ecal_hits()`                           | `const std::vector<ecal_truth_index>&`    | Keys of the ECAL hits of the particle itself                                   |
| `grain_hits()`                          | `const std::vector<grain_truth_index>&`   | Keys of the GRAIN hits of the particle itself                                  |
| `for_each_hit(f)`                       | `void`                          | Calls `f(const EDEPHit&)` on every hit of the three key vectors (ufw job only)           |
| `accumulate_on_hits(f, init)`           | `Acc`                           | Folds `acc = f(acc, hit)` over the same hits, starting from `init` (ufw job only)        |
| `for_each_segment(f)`                   | `void`                          | Calls `f(const segment&)` on every segment, in step order                                |
| `for_each_segment(r, f)`                | `void`                          | The same, on the segments of region `r` only                                             |
| `accumulate_on_segments(f, init)`       | `T`                             | Folds `acc = f(acc, segment)` over the segments, starting from `init`                    |
| `accumulate_on_segments(r, f, init)`    | `T`                             | The same, on the segments of region `r` only                                             |
| `length()`                              | `double`                        | Length of the trajectory, sum of \|ds\| [mm]                                             |
| `length(r)`                             | `double`                        | Length inside region `r` [mm]                                                            |
| `n_segments(r)`                         | `int`                           | Number of segments in region `r`                                                         |
| `dE()`                                  | `double`                        | True energy lost along the trajectory, sum of `segment::dE` [MeV]                        |
| `dE(r)`                                 | `double`                        | True energy lost inside region `r` [MeV]                                                 |
| `first_entry(r)`                        | `crossing`                      | Where the track first enters `r`: `begin()` if it starts inside, all NaN if it never enters |
| `last_exit(r)`                          | `crossing`                      | Where the track last leaves `r`: `end()` if it ends inside, all NaN if it never enters   |

A `crossing` has `position` (`vec_4d`, mm and ns), `p` (`mom_3d`, true momentum, MeV) and `interpolated` (true for a
cut between two trajectory points, false for a trajectory point). The position is the sum of `begin()` and of the
`ds` and time spans of the segments before it: a segment stores only its displacement. The visible energy in a
region, from the segments, is `accumulate_on_segments(r, [](double a, const auto& s) { return a + s.dE_vis; }, 0.0)`.

Fields of a `segment`:

| Field                   | Content                                                                                  |
|-------------------------|------------------------------------------------------------------------------------------|
| `ds`                    | Displacement from the start of the segment to its end [mm]                               |
| `sigma_xs`              | 0: a true trajectory is exact                                                            |
| `q_r`                   | Charge-curvature: not filled (NaN)                                                       |
| `dE`                    | True energy lost along the segment, `E(p_start) - E(p_stop)` [MeV]                       |
| `dE_vis`                | Visible energy of the hits of the particle itself in the segment [MeV]                   |
| `dT`                    | Time interval: `earliest()` the start, `latest()` the end [ns]                           |
| `p_start`, `p_stop`     | True momentum at the start and at the end of the segment [MeV]                           |
| `process`, `subprocess` | Geant4 process type and subtype of the start point; -1 if the segment starts at a cut    |
| `region`                | Region of SAND that contains the whole segment                                           |

The `push(...)` methods are for the filler: they append a hit key or a segment (and move `end()`).

### Identity

| Member      | Content                                                                    |
|-------------|----------------------------------------------------------------------------|
| `track_id`  | Geant4 track id                                                            |
| `parent_id` | Geant4 track id of the parent; -1 for a primary                            |
| `pdg`       | PDG code, signed                                                           |
| `p_start`   | 4-momentum at the vertex                                                   |
| `p_end`     | 4-momentum at the last trajectory point, with the mass of the particle     |

A trajectory attached to the root of the tree whose parent was not saved has `parent_id` set to that parent.

### Segments and regions

Each segment lies in one region of the geometry, a `sand::subdetector_t`:

- active: `DRIFT` or `STT` (the tracker of the geometry), `ECAL`, `GRAIN`, with the same codes as the hit
  collections of edep-sim, although a region and a hit collection are not the same thing;
- passive: `MAGNET` (coil and cryostat), `YOKE`, `SAND_AIR`, `HALL`, `ROCK`, `PLANES`;
- `OTHER`: a point in none of them (outside the rock, or outside the world).

The region of a point is the one of the innermost volume above it, in the navigator, that is a region root (the
TGeoVolume names of the table in `true_track_filler_details.cpp`, as `sand tree`). The straight line between two
consecutive trajectory points is walked with exact geometry navigation, as `trackerLengthBetween` of `sand tree`: if
it stays in one region it gives one segment, where it crosses from one region to another it is cut, with time and
momentum interpolated linearly at the cut. Segments exist in all the regions, passive ones included.

Each segment carries the Geant4 process and subprocess of its start point: -1 for a segment that starts at a cut,
where there is no trajectory point. `first_entry(r)` and `last_exit(r)` give the position, time and momentum where the
track first enters and last leaves region `r`; a crossing is exact when it is a trajectory point (e.g. a boundary
point saved with `/edep/db/set/trajectoryBoundary`), interpolated when it is a cut. edep-sim stores |p| = 0 at the
last point of a particle killed in flight (hadronic inelastic, Geant4 process 4/121, or decay, process 6), although
the particle still had its momentum there: a cut in that last step takes the momentum of the previous point instead of
an interpolation toward 0, as `momentumAt` of `sand tree`.

A track with a single trajectory point gets one segment of zero length at that point (`dE` = 0), which holds the
visible energy of its hits. A trajectory with no points gives a track with no segments and `begin()`, `end()` and
`p_end` all NaN.

Per-region sums for any region, passive ones included, are `length(r)`, `dE(r)` and `n_segments(r)`, or any other
with `for_each_segment(r, f)` and `accumulate_on_segments(r, f, init)` (see Getters).

### Energy on a segment

- `segment::dE`: true energy lost along the segment, `E(p_start) - E(p_stop)` with the mass of the particle, so the
  `dE` of all the segments add up to the energy at the first trajectory point minus the one at the last.
- `segment::dE_vis`: visible energy of the particle itself in that segment, the sum of the energy deposits
  (`EDEPHit::GetEnergyDeposit`, no quenching) of its own hits, each given to the segment whose time interval
  contains the time of the midpoint of the hit.

### Hits

Each hit is attributed to `Contrib[0]` (hit map of `EDEPTrajectory`). edep-sim sorts the contributors of a hit by
track id and a descendant always has a larger id than its ancestors, so a hit shared by a particle and one of its
descendants goes to the particle. The family of a particle is the particle plus all its descendants through the
`ParentId` chain. `TG4HitSegment::PrimaryId` is not used.

Hits exist only in the sensitive volumes: in SAND the tracker (`Straw` or `DriftVolume`), the active slabs of the
ECAL (`EMCalSci`) and the LAr of GRAIN (`LArHit`); the passive material (e.g. the lead of the ECAL) records nothing.
The detector of a hit is its hit collection (STT or DRIFT for the tracker, ECAL, GRAIN), not the region of the
segment it lies on. Hits outside SAND (e.g. the MPD in the hall of the DRIFT geometries) count only in `dE_vis` and
in `segment::dE_vis`, and have no key.

The layer and module of a tracker or ECAL hit are found by navigating the geometry at the midpoint of the hit, then
at its start and stop, and read from the `sand::geo_id` that geoinfo gives for its path: supermodule and plane for the
tracker (`geoinfo::tracker_info::id`, for DRIFT, STT and the generic drift), region, supermodule and plane for the
ECAL (`geoinfo::ecal_info::id`). The layer is the plane of a module, the module is the supermodule. GRAIN is one
volume of LAr, with no layers or modules.

### Members per detector

Stored as members, as `sand tree`, so that they can be read without the sandreco libraries (`TTree::Draw`, uproot).
`<det>` is `tracker`, `ecal` or `grain`.

| Member                     | Source   | Content                                                                        |
|----------------------------|----------|--------------------------------------------------------------------------------|
| `n_<det>_segments`         | segments | Segments of the track in the region of the detector (`STT` + `DRIFT` for the tracker) |
| `n_<det>_hits`             | hits     | Hits of the particle itself; tracker and ECAL: those found in a layer          |
| `n_<det>_hits_family`      | hits     | Hits (edep-sim hit segments) of the particle and of all its descendants        |
| `n_<det>_layers`           | hits     | Distinct layers among the own hits (tracker and ECAL)                          |
| `n_<det>_modules`          | hits     | Distinct modules among the own hits (tracker and ECAL)                         |
| `dE_vis_<det>`             | hits     | Visible energy of the hits of the particle itself                              |
| `dE_vis_<det>_secondary`   | hits     | Visible energy of the hits of all its descendants                              |
| `dE_vis`                   | hits     | Visible energy of the particle and its descendants, every hit collection       |

The sum of `segment::dE_vis` over the segments of a region can differ slightly from `dE_vis_<det>` at a region
boundary: see [`docs/true_track.md`](../../../../docs/true_track.md).

## Test

`tests/framework/085_true_track_filler.json`, described in `tests/framework/085_modules/README.md`.
