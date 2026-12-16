# Tracker: pattern recognition

The pattern recognition of the tracker groups the hits of a spill into tracks: time windows, then seeds, then track
finding, before the final fit. This page describes each step: the time windows, the seeds and the track finding; the
steps that follow will add their sections.

## Time windows

A spill lasts about 10 µs: the tracker sees the particles of the interactions in its targets and of interactions in the
rest of the detector (the ECAL, the magnet, the rock), at different times. Seed and track finding work on groups of
hits compatible in time: the time windows.

### Module

`sand::tracker::spill_slicer` (`src/processes/tracker/spill_slicer/`) reads the store of tracker hits, `tracker_hits`
(made by `sand::tracker::tracker_hit_builder`), and produces only the windows, as `sand::reco::timeranges`. The hits are
not copied, split or changed. It follows the pattern of the ECAL and GRAIN slicers (`sand::ecal::spill_slicer`,
`sand::grain::spill_slicer`). The requirements and products are in the Doxygen block of the module. Every key is
required; the values, units and justifications are in the reference configuration `config/tracker/spill_slicer.json`
(convention in [Configuration of the chain](configuration.md)):

<!-- reference table: spill_slicer -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `margin` | 10.0 | ns | Measured, issue 188: the largest gap between the hits of a reconstructable particle is at most 3.1 ns over the 56,572 reconstructable particles of the guns, single interactions and spills; 10 ns covers it three times over, about 3 sigma of the 3.5 ns TDC resolution, and merges 2 of the 343 pairs of consecutive windows of different interactions of the spills (docs/tracker/pattern_recognition.md, section Time windows, Choice of the margin). |
| `min_hits` | 1 | hits | Hand-chosen: no window is dropped; the seed building has its own cut on the wires of a seed (min_wires of the seed builder). |
<!-- end of reference table -->

```json
{
  "sand::tracker::spill_slicer" : { "margin" : 10.0, "min_hits" : 1 },
  "reqs" : { "hits" : "tracker_hits_store" },
  "prods" : { "timeranges" : "tracker_timeranges" }
}
```

### Algorithm

Each hit carries the interval of the times at which its particle can have crossed the plane of the wire, given its TDC
(`sand::tracker::hit::t()`, issue 176): with the reconstruction calibration of the Kalman engine (drift velocity v_d,
wire velocity v_w, offset t0), earliest = TDC - (max_radius / v_d + length / v_w + t0), latest = TDC - t0, best = the
midpoint. In the drift chambers of the samples below the interval is 224 to 240 ns wide, dominated by the maximum drift
time: the window of the hits of one interaction is about 470 ns wide (median), the spread of the crossing times plus the
width of the intervals.

1. The hits are sorted by the start (earliest) of their interval; equal starts by position in the store, so that the
   result does not depend on anything but the hits.
2. A window starts with the first hit. Each following hit joins it if its interval overlaps the window, or starts at
   most `margin` after its end (start - end <= margin); otherwise it starts the next window. The end of a window is the
   largest end of the intervals of its hits.
3. Each window is a `sand::reco::timerange`:
   - `earliest`: the start of its first hit;
   - `latest`: the smallest double above the largest end of its hits. The windows are half-open, [earliest, latest),
     as those of the ECAL slicer, and the hits are selected by the start of their interval: the bound must be above
     the last of them;
   - `best`: the median of the best times (interval midpoints) of its hits, the midpoint of the two central values for
     an even number of hits.

The windows are ordered and disjoint by construction (a window starts more than `margin` after the end of the previous
one), and each hit belongs, by the start of its interval, to exactly one window; its whole interval is inside it. A
window with fewer than `min_hits` hits (1 in the reference) is dropped, and its hits are in no window. A hit whose
interval is not finite is an error (`UFW_ERROR`); the hit builder never makes one.

**Choice of `best`.** The median of the best times of the hits is insensitive to the few hits far from the bulk of the
window (a late particle that joins it, a hit at the edge of a window that merges two groups), which a midpoint of the
extent or a mean would follow. On the samples below, `best` minus the median true crossing time of the digits of the
window (windows of at least 10 hits, margin 25 ns) is -5 ns in the gun samples (16-84%: -13 to +3 ns), -11 ns (-21 to +2
ns) for single neutrino interactions and -7 ns (-23 to +6 ns) in the spills. The windows only need `earliest` and
`latest`; `best` orders them (`sand::reco::timeslicer` requires windows ordered by `best`) and is a starting value for
the time of the tracks of the window.

### Choice of the margin

The recommended margin is **10 ns**. It comes from the study of issue 188, with the Monte Carlo truth of the tracker
digits (`sand::tracker::mc_truth`, issues 180 and 181) on the local integration of the tracker chain: digitization
(`drift_fast_digi`, seed 188), `tracker_hit_builder` (engine calibration with t0 offset 0), the slicer, and a study
module that computes the windows for margins of 0, 10, 25, 50 and 100 ns in the same job. The owner of a digit is the
particle that set its TDC; the interaction of a particle is the interaction number of its top ancestor. A particle is
*reconstructable* as in the validation of issue 181 (`docs/tracker/validation.md`): charged, at least 10 owned digits in
at least 2 stations with digits. Samples (geometry `nd_hall_with_lar_tms_sand_drift1_v2026.03.06`, field 0.6 T):

- the 28 particle-gun samples (e±, µ±, π±, protons, 100 MeV to 4 GeV, 1000 events each);
- 868 single neutrino interactions (`sand_events_nominal_FHC.edep.ndlarfid.sanddrift1.0-49`);
- 250 full spills (`sand_events_nominal_FHC.convert2edepsim.ndlarfid.sanddrift1.0000000.OVERLAY.250s`): 372 hits per
  spill (median; 0 to 1621), 3 interactions with tracker digits per spill, 2 of them with a reconstructable particle
  (medians).

**Particle guns: one window per event.** Events with exactly one window, out of 28,000 events with hits:

| margin [ns] | 0 | 10 | 25 | 50 | 100 |
|---|---|---|---|---|---|
| events with one window | 27,373 | 27,374 | 27,377 | 27,386 | 27,395 |

None of the 669 additional windows (margin 25 ns) has the primary particle as the owner of most of its hits: it is the
positron of a µ+ decay in 327 of them (mostly the π+ samples), an electron with a neutron parent in 155, other
secondaries in the rest. They are 0.4 to 5.6 µs after the end of the first window (16-84%, median 2.1 µs; the closest
25.2 ns): delayed secondaries, correctly in a window of their own. No reconstructable particle of the guns (52,875) has
its hits in more than one window, at any margin.

**Spills.** Per margin, over the 250 spills:

| margin [ns] | windows per spill | reco. particles with all owned hits in one window | windows with >= 2 interactions | windows with >= 2 interactions with a reco. particle | reco. interactions sharing their window with another |
|---|---|---|---|---|---|
| 0 | 2.4 | 800 / 800 | 80 / 589 (13.6%) | 66 (11.2%) | 137 / 573 (23.9%) |
| 10 | 2.3 | 800 / 800 | 81 / 587 (13.8%) | 67 (11.4%) | 140 / 573 (24.4%) |
| 25 | 2.3 | 800 / 800 | 83 / 585 (14.2%) | 69 (11.8%) | 144 / 573 (25.1%) |
| 50 | 2.3 | 800 / 800 | 85 / 581 (14.6%) | 70 (12.0%) | 147 / 573 (25.7%) |
| 100 | 2.3 | 800 / 800 | 88 / 577 (15.3%) | 73 (12.7%) | 154 / 573 (26.9%) |

| margin [ns] | window width, 16 / 50 / 84% / max [ns] | hits per window, 16 / 50 / 84% / max | windows with one hit | interactions per window, mean / max |
|---|---|---|---|---|
| 0 | 446 / 467 / 568 / 1154 | 27 / 202 / 299 / 1343 | 4.1% | 1.15 / 3 |
| 10 | 446 / 467 / 571 / 1154 | 27 / 202 / 300 / 1343 | 4.1% | 1.16 / 3 |
| 25 | 446 / 467 / 577 / 1154 | 26 / 202 / 301 / 1343 | 4.1% | 1.16 / 3 |
| 50 | 449 / 467 / 580 / 1154 | 27 / 203 / 302 / 1343 | 4.0% | 1.17 / 3 |
| 100 | 449 / 467 / 586 / 1307 | 27 / 204 / 304 / 1343 | 4.0% | 1.17 / 3 |

The single interactions give the same picture: no reconstructable particle (2,897) split at any margin, 1.1 windows
per event. The windows and the keys per window take 0.02 to 0.04 ms per spill on average (at most 0.4 ms), measured
alone on one core: negligible in the job (9 s for the 250 spills, digitization and truth of the study included).

**Why 10 ns.** The margin protects the particles, and costs merges of interactions.

- *Particles.* The largest gap between the hits of a reconstructable particle (the start of a hit minus the largest
  end of its hits before it, in the order of the starts: the smallest margin that keeps the particle in one window
  by its own hits) is at most 3.1 ns over the 56,572 reconstructable particles of the three samples; it is above 0
  for 2 of them (kept in one window at margin 0 by hits of other particles) and never above 10 ns. Typically the
  intervals overlap by more than 200 ns (median gap -227 ns in the guns), and 99.9% of the particles of each sample
  have a gap below -49 ns. 10 ns covers the largest gap seen three times over, about 3 sigma of the 3.5 ns TDC
  resolution.
- *Merges.* The margin merges two windows whose gap is at most the margin. Of the 343 pairs of consecutive windows of
  the spills at margin 0 whose dominant interactions differ (or one of which has no owned hit), 2, 4, 7 and 11 have a
  gap of at most 10, 25, 50 and 100 ns. Of the 677 pairs of consecutive windows of the same gun event (delayed
  secondaries), 2, 8, 19 and 29.
- *What the margin does not change.* A quarter of the reconstructable interactions of a spill share their window with
  another one at any margin: their hits overlap in time. The two interactions of such a window are 84 to 458 ns apart
  (16-84%, median 288 ns), less than the width of a window; separating them is the task of seed and track finding.

### Using the windows

A consumer (seed, track finding) reads the store and the windows and slices locally; the hits are never copied. The
header `include/tracker/time_windows.h` gives what it needs:

- `sand::tracker::timed_hit`: a time-ordered reference to a hit of the store, its key and `t()`, the start of its
  crossing interval, the time of the windows. It is what `sand::reco::timeslicer` slices.
- `sand::tracker::time_ordered_hits(hits)`: the hits of the store as `timed_hit`, ordered by `t()`, equal times by
  position in the store.
- `sand::tracker::hits_per_window(hits, windows)`: the keys of the hits of each window, one vector per window in the
  order of the windows (empty for a window without hits), each ordered by time; made with
  `sand::reco::timeslicer::slice_disjoint()`. The windows must be ordered and disjoint, as the slicer makes them.

```cpp
#include <tracker/time_windows.h>

auto const& hits    = get<sand::tracker::tracker_hits>("hits");
auto const& windows = get<sand::reco::timeranges>("timeranges");
auto const keys     = sand::tracker::hits_per_window(hits, windows);
for (std::size_t w = 0; w < windows.size(); ++w) {
  for (auto const& key : keys[w]) {
    auto const& hit = *key; // the hit, in the store of the context
  }
}
```

### Tests

- `tracker_time_windows` (standalone, `tests/standalone/spill_slicer`): the algorithm and the adapter on constructed
  hits: overlapping and separate intervals, a gap below, at and above the margin, identical start times (order by
  key), a single hit, an empty store, `min_hits`, invalid intervals, windows and parameters.
- `tracker_spill_slicer_config` (standalone, same folder): the configuration of the module; the reference is accepted;
  a configuration that is not an object, a missing `margin` or `min_hits`, and invalid values of `margin` (negative,
  NaN, infinite, not a number) and `min_hits` (below 1, not an integer) are rejected with `std::invalid_argument`.
- `410_tracker_spill_slicer` and `411_tracker_spill_slicer_rerun` (framework): digitization, `tracker_hit_builder`
  and the slicer on the first three events of the test sample of the image; each has one window that contains all its
  hits, the windows agree with an independent check of the rules above, and a second run of the chain gives the same
  windows bit for bit.

## Seeds

Inside each time window, the seed finder builds the starting points of the track finding: a state (x, y, tx, ty, q/p,
t) on a wire plane, with a wide covariance and a time of its own. The time matters as much as the state: a quarter of
the windows of a spill hold two interactions, 288 ns apart (median, issue 188), and the hits of a window cover about
240 ns of crossing times each; the time of a seed tells the interactions apart, and the Kalman fit (DAF) needs it
within a few ns to choose the sides of the wires (a 10 ns error gives 96% correct sides, 20 ns 76%).

### Data type: the seed contract

`sand::tracker::seed` (`include/tracker/seed.h`, collection `sand::tracker::seeds`) is the contract between any seeder
and the track fit: plain ROOT-streamable data, with no dependence on the Kalman library and no field naming the
algorithm that made it (one collection per seeder). A new seeder fills it and the Kalman fit consumes it with no change
of interface.

- `z` [mm]: the plane of the state, a global z; `z_direction`: +1 or -1, the sign of p_z (the seed finder of this
  page sets +1: motion downstream).
- `state`: the global frame of `sand::geoinfo`, at `z`, in the layout of `sand::tracker::track`, named indices
  `track::X`, `track::Y` [mm], `track::TX`, `track::TY` (dx/dz, dy/dz), `track::QOP` [1/MeV, q in units of e],
  `track::T` [ns]: the time at which the particle crosses `z`, with the time of flight at beta = 1
  (`kalman::s_seed_time_hypothesis`) between the seed plane and its wires.
- `covariance`: the uncertainty of the state that the seeder gives the fit, the prior and search window of the track
  finding, not the error of a fit (it may be wider); lower triangle by rows, `cov(i, j)`, `set_cov(i, j, v)`; it may
  be non-diagonal.
- `window`: the index of its time window; `hits`: the keys of its hits in the `tracker_hits` store, sorted, each once,
  exactly the hits of its quality (a hit may belong to several seeds).
- `chi2`, `ndf`: the quality of the state on its hits, computed only by `kalman::seed_quality()` (below); ndf >= 1,
  so a seed has at least 7 hits.

The station points, views and the internal chi2s of the seed finder are not part of the contract: the finder keeps
them inside (`seeding.hpp`), and the validation recomputes what it needs from the hits (the views of the stations of a
seed).

### Quality of a seed: kalman::seed_quality()

`sand::tracker::kalman::seed_quality(seed, hits, wire_lookup, session)` (`kalman/track_conversion.hpp`, engine layer
`sand_tracker_kalman_engine`, next to the seed conversions `to_kalman_state(seed)` and `set_seed_state()`) returns
{status, reason, chi2, ndf}; an overload takes `sand::geoinfo::tracker_info` for the wires. For each hit the seed state
is propagated with the session, field only (`session::propagate_in_field()`, beta = 1), to the plane of its wire, and
the TDC is compared with the measurement model of the DAF:

    r = TDC - (t + L / v_w + |d| / v_d + t0_offset),    chi2 = sum r^2 / sigma_t^2,    ndf = hits - 6

with d the distance of closest approach of the propagated state to the wire, L the distance of that point from the
readout end, the calibration of the session, and sigma_t = `calibration.time_resolution`, the measurement variance of
the DAF. The distance is unsigned: no left-right choice is made; `kalman::wire_time()` takes a side, and the side used
is the sign of d, which gives exactly |d|. The state is taken as exact: its covariance is not used, and there is no
multiple scattering and no energy loss (field-only propagation). A seed with fewer than 7 hits (ndf < 1), a hit twice,
a key outside the store or a state that is not finite is refused with `std::invalid_argument` (`std::out_of_range` for
the key). The failures that depend on the data are a status, not an exception, as for the DAF (`daf_outcome`):
`propagation_failed` (the propagation to the plane of a wire fails, for example a state too steep for the
propagator) and `residual_not_finite` (a TDC that is not finite), with a reason naming the hit, chi2 NaN and ndf 0.
The seed finder and the reseeding of the track finder drop such a seed, count it (in the debug log of the seed finder
and the log of each event of the track finder) and log its reason with UFW_DEBUG; `seed_validation` counts the
stored seeds whose quality fails (`seeds.quality_failures`, 0 for a seeder that keeps the rule below).

**Rule for every seeder**: the `chi2` and `ndf` of a seed are those of `seed_quality()` on its state and hits; a
seeder may use any chi2 of its own to search, but never publishes it. Its module tests repeat the check of
`sand::test::tracker_seed_finder_check` (`tests/framework/412_modules`): ndf >= 1, ndf = hits - 6, and chi2 and ndf
equal, bit for bit, to `seed_quality()` recomputed with a session of the engine.

### Module

`sand::tracker::seed_finder` (`src/processes/tracker/seed_finder/`) reads the hits and the windows of
`sand::tracker::spill_slicer` and produces the seeds. It has no settings: the seeds are built by the global
`sand::tracker::seeding::seed_builder` (library `sand_tracker_seeding`, `src/data/tracker/seeding/`), configured once in
`globals` and shared with the reseeding of the track finder ([Configuration of the chain](configuration.md), section
"The global of the seeds"). The algorithm is in `seeding.hpp` and `seed_pipeline.hpp`, usable without the framework;
the propagations, the calibration and `seed_quality()` use a session of `sand::tracker::kalman::engine`, which the
seed finder owns and passes to `seed_builder::build()`.

A job with the seed finder must therefore list `"sand::tracker::seeding::seed_builder"` in `globals`, with every key of
its reference below. Without it the seed finder fails at configuration with the message of ufw
`Caught exception during configuration of task sand::tracker::seed_finder: [json.exception.out_of_range.403] key
'sand::tracker::seeding::seed_builder' not found` ([Configuration of the chain](configuration.md), section "The global
of the seeds").

Every key of the global is required; a missing key, a wrong type or a value out of range stops the job at configuration
with `std::invalid_argument`. The values, units and justifications are in the reference configuration
`config/tracker/seed_builder.json`:

<!-- reference table: seed_builder -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `points.max_chi2` | 9.0 | - | The 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom: two coordinates from three views. |
| `points.min_crossing` | 0.05 | - | Geometric scale: below sin 5 deg = 0.087, the smallest angle between two views of the drift geometry, so that every pair of views of a station crosses, and above 0, so that parallel views do not. |
| `triplets.max_gap` | 1 | stations | Design choice of issue 189: three stations, at most one skipped. Values above 1 are accepted but have not been studied. |
| `triplets.max_slope` | 2.0 | - | Hand-chosen (63 deg from z in the bending plane), to be tuned with the seed validation: particles above it have no seed (issue 189). |
| `triplets.max_line_chi2` | 9.0 | - | The 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom: a line through three points. |
| `bending_frame.min_sin` | 0.1 | - | Hand-chosen: the field must be at least about 6 deg from z for the stations to measure its curvature (a field along z bends in xy). The field of SAND is along x, sine 1. |
| `fit.max_iterations` | 10 | - | Hand-chosen, to be tuned with the seed validation. |
| `fit.convergence` | 0.01 | ns | Resolution scale: 1/350 of the 3.5 ns time resolution. |
| `fit.prior_position` | 20.0 | mm | Geometric scale: the wire pitch; a station point is known within a cell. |
| `fit.prior_slope` | 0.5 | - | Hand-chosen, wide against the slope errors of a triplet (0.03, issue 189), to be tuned. |
| `fit.prior_qop` | 0.01 | 1/MeV | Hand-chosen (the q/p of 100 MeV), wide against the errors of a triplet, to be tuned. |
| `fit.start_offsets` | [0.0, -4.0, 4.0] | mm | Measured, issue 189: seven starts gain at most 1.4 points of seeds with a time within 5 ns on the particle guns. |
| `fit.ambiguity_chi2` | 4.0 | - | The chi2 difference of 2 sigma on one parameter, the time. |
| `min_wires` | 7 | wires | 6 parameters + 1: the least number of wires for ndf >= 1 in kalman::seed_quality(), also the least value accepted. |
| `max_chi2_ndf` | 5.0 | - | The 99.73% quantile (3 sigma) of chi2 / ndf at the typical ndf = 3 (4.7). Measured, issue 189: against 10, +2 to +4 points of seeds with a time within 5 ns and half the fakes, for 0 to 2 points of efficiency (docs/tracker/pattern_recognition.md, section Seeds, Validation). |
| `min_momentum` | 20.0 | MeV | Hand-chosen, to be tuned with the seed validation. |
| `window_tolerance` | 10.0 | ns | The margin of the spill slicer (issue 188), about 3 sigma of the 3.5 ns time resolution. |
| `unique_points` | true | - | Hand-chosen (one seed per downstream station point), to be tuned with the seed validation. |
| `covariance.sigma_x` | 2.0 | mm | Measured, issue 190: the core of the x residual of the matched seeds is 1.6 to 2.5 mm, and with this value the core width of the x pulls is 0.79 to 1.25 (28 guns, single interactions, spills). x is about ten times less precise than y: the wires measure mainly y, x only through the stereo views at +-5 deg. With one value of 5 mm for x and y and 0.1 for tx and ty, as before issue 190, the core widths of the pulls were 0.03 to 0.4. |
| `covariance.sigma_y` | 0.2 | mm | Measured, issue 190: the core of the y residual of the matched seeds is 0.16 to 0.26 mm; core width of the y pulls 0.79 to 1.30. |
| `covariance.sigma_tx` | 0.03 | - | Measured, issue 190: the core of the tx residual of the matched seeds is 0.024 to 0.055; core width of the tx pulls 0.81 to 1.23 (e- of 250 MeV 1.82: the multiple scattering of low momenta, which one fixed covariance does not follow). |
| `covariance.sigma_ty` | 0.01 | - | Measured, issue 190: the core of the ty residual of the matched seeds is 0.0076 to 0.016; core width of the ty pulls 0.76 to 1.41 (e- of 250 MeV 1.62). |
| `covariance.sigma_qop_relative` | 0.5 | - | Measured, issue 189: q/p pulls of core sigma 0.5 to 0.9 above 250 MeV. The term covers the multiple scattering, which the time fit does not model; relative to \|q/p\|. |
| `covariance.sigma_qop_min` | 0.0001 | 1/MeV | Hand-chosen: the q/p of 10 GeV, a floor for straight seeds. |
<!-- end of reference table -->

The literals left in the code are mathematics (the standard deviation of a uniform distribution, sqrt(12); midpoints;
the three points of a triplet) and two rounding tolerances: the collinearity test of the circle (relative 1e-12) and
the angle under which two wires are parallel, one view (1e-6 rad, `seeding::station_layout::s_same_direction`).

```json
"globals" : {
  "sand::tracker::seeding::seed_builder" : { "points" : { "max_chi2" : 9.0, "min_crossing" : 0.05 }, "..." : "..." }
},
"run" : [
  {
    "sand::tracker::seed_finder" : {},
    "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges" },
    "prods" : { "seeds" : "tracker_seeds" }
  }
]
```

### Geometry seen by the seeds

The finder takes everything from `sand::geoinfo`; with the drift geometry of the samples below
(`sand_drift1_v2026.03.06`, default drift configuration) it finds:

- 81 stations, ordered by the mean z of their wires (`stations()` is not ordered by z): consecutive stations 35.1 mm
  apart (72 gaps), 48.9 mm (7), 24.1 and 40 mm;
- three views per station, the distinct wire directions: 0° (x, the wires along x measure y), -5° and +5°, in planes
  10 mm apart; wire pitch 20 mm, cells of radius up to 11.2 mm, wires up to 3.2 m long;
- `wire::is_adjacent()` relates a wire to its two neighbours in its view, but also to 33 to 40 wires of the other views
  of its station (closest approach below 27.6 mm, as the views cross): groups are restricted to one view;
- the field (0.6, 0, 0) T: the bending plane is y-z, the plane orthogonal to the field at the last point of a triplet.
  All the views measure mostly y, the bending coordinate; x is measured only through the ±5° stereo angle, about 16
  times worse.

### Algorithm

1. **Station points.** In each view of each station, hits on the same or adjacent wires form a group; its coordinate
   across the wires is the mean of its distinct wires, with a standard deviation (span + 2 r_max) / sqrt(12). Three
   groups of different views make a point if they cross within `points.max_chi2` (1 dof): the third view removes the
   ghosts of the crossing of two. Two groups make a point flagged as two-view only if neither is in a point of three
   views and the views cross at |sin| >= `points.min_crossing`. The covariance of a point is the least-squares one:
   with ±5° stereo, x is known 16 times worse than y.
2. **Triplets.** From the most downstream station, each point not yet used is the last of a triplet with points of two
   stations upstream, at most `triplets.max_gap` stations skipped (1 in the reference, the design choice; values
   above 1 are accepted but have not been studied). The non-bending coordinate must follow a line
   (`triplets.max_line_chi2`), the bending one a slope below `triplets.max_slope` between points. A circle through
   the three points in the bending plane gives the slopes at the last point and q/p: p_T = 0.3 B R, the charge from
   the side of the centre (motion downstream).
3. **Time.** The state and the time are fitted to the TDC of the wires of the triplet (one hit per wire, the
   earliest), with the measurement model of the Kalman fit (`kalman::wire_time()`: TDC = t + L / v_w + |d| / v_d + t0,
   calibration of the engine) and propagation at beta = 1 from the seed plane to each wire: the time of the seed is the
   crossing time at its plane. The sides of the wires are unknown and the wire grids of the views are aligned, so a
   shift of the track across the wires changes the drift distances of most wires together: the fit starts from the
   triplet state and from copies of it moved by `fit.start_offsets` along the bending coordinate (y here, the one all
   the views measure), and keeps the smallest chi2. This chi2 steers the search only.
4. **Quality.** The seed is the fitted state on the hits of the fit; its `chi2` and `ndf` are those of
   `kalman::seed_quality()`. A seed with a failed fit, chi2 / ndf (of `seed_quality()`) above `max_chi2_ndf`, fewer
   than `min_wires` wires, a momentum below `min_momentum` or a time outside its window by more than
   `window_tolerance` is rejected. Since the fit and `seed_quality()` use the same model, state and hits, the two
   chi2s are equal up to rounding; the fit also has a prior, which is not part of either.
5. **Selection and covariance.** Of the triplets ending on one point, the one with the smallest chi2 / ndf is kept;
   the seeds of a station are accepted by increasing chi2 / ndf, each with points not yet in a seed
   (`unique_points`). The covariance is diagonal: `covariance.sigma_x`, `sigma_y`, `sigma_tx` and `sigma_ty` for x,
   y, tx and ty, for q/p the fit variance scaled by chi2 / ndf when above 1 plus (`covariance.sigma_qop_relative`
   q/p)^2 for the multiple scattering (at least `covariance.sigma_qop_min`^2), for t the fit variance, scaled the same
   way, plus the square of the largest time difference of the other starts within `fit.ambiguity_chi2` of the best
   chi2.

The seeds are ordered by window, then by station from downstream, then by chi2 / ndf: the order and the values depend
on the hits only.

### Validation

Measured with `sand::tracker::seed_validation` (`docs/tracker/validation.md`, section "Seeds"), the default
configuration, on the local integration of the tracker chain (tracking-integration with issues 181, 188 and 189):
digitization (`drift_fast_digi`, seed 189), `tracker_hit_builder` (engine calibration with t0 offset 0), the slicer
(margin 10 ns), the seed finder. Geometry `nd_hall_with_lar_tms_sand_drift1_v2026.03.06`, uniform field 0.6 T along x.
A particle is reconstructable as for the tracks (charged, 10 owned digits in 2 stations); a seed is matched to the
owner of most of its digits. Residuals are seed minus truth on the seed plane, for every matched seed (a particle has
several). The requirements are those of the fit studies: every reconstructable particle with a seed, q/p within 20%
(issue 169), t within 2 to 5 ns (DAF).

The numbers below are those of the default configuration, `max_chi2_ndf` 5. The seed contract was checked first at
the earlier default 10, before and after the change, on the same samples: the seeds were the same, with the same state
and time bit for bit, and the chi2 of `seed_quality()` equals the chi2 of the time fit within 7e-16 relative; the only
change was the hits of a seed, now exactly the wires of its fit (0.1 to 2% of the seeds lost a second hit on a wire).
The covariance per coordinate (issue 190, "Choice of the defaults") changes only the covariance of x, y, tx and ty
of the seeds, set after their fit: the summaries of the seed validation are the same as with single values, apart from
the pulls of these four (10 samples compared, every value), so the numbers below hold. On the 30 samples no stored
seed fails `seed_quality()` (`seeds.quality_failures` 0).

**Particle guns** (28 samples, 1000 events each; ranges over the samples):

| | e± | µ± | π± | protons |
|---|---|---|---|---|
| primaries with a seed | 99.1 - 100% | 100% | 97.9 - 99.6% | 98.8 - 99.7% |
| seeds per primary | 7.6 - 11.8 | 10.9 - 13.3 | 9.5 - 11.3 | 2.9 - 11.9 |
| fake seeds | <= 0.1% | 0 | <= 0.01% | <= 0.1% |
| t: core sigma [ns] | 1.5 - 2.0 | 1.4 - 2.1 | 1.5 - 2.0 | 1.5 - 1.9 |
| t: within 2 ns / 5 ns | 56 - 80% / 78 - 98% | 58 - 84% / 81 - 99% | 60 - 81% / 83 - 98% | 69 - 78% / 95 - 98% |
| pull t: core sigma | 1.01 - 1.07 | 0.99 - 1.10 | 1.05 - 1.11 | 1.07 - 1.19 |
| dp/p: core sigma | 0.22 - 0.51 | 0.32 - 0.57 | 0.32 - 0.52 | 0.40 - 0.51 (1.3 at 100 MeV) |
| dp/p within 20% | 21 - 60% | 15 - 47% | 20 - 45% | 22 - 35% |
| pull q/p: core sigma | 0.5 - 2.0 | 0.6 - 0.9 | 0.6 - 0.9 | 0.8 - 1.2 |
| charge correct | 70 - 91% | 76 - 98% | 75 - 95% | 86 - 96% |
| y, x: core sigma [mm] | 0.17 - 0.26, 1.7 - 2.5 | 0.16 - 0.20, 1.6 - 1.7 | 0.16 - 0.21, 1.6 - 1.7 | 0.17 - 0.22, 1.6 - 1.9 |
| ty, tx: core sigma | 0.009 - 0.016, 0.027 - 0.055 | 0.008 - 0.009, 0.024 - 0.028 | 0.008 - 0.009, 0.025 - 0.028 | 0.008 - 0.014, 0.025 - 0.035 |

The negative particles of the guns have the worse time: µ- 2 GeV 81% within 5 ns, µ+ 2 GeV 94%. The difference
follows the sign of ty, not the charge (the guns point along z and the field bends the negative particles towards
ty < 0): the seeds with a time standard deviation above 20 ns are 7.3% of the µ- 2 GeV seeds, 0.1% of the µ+ ones
with ty > 0, and 3.2% of the e+ 2 GeV seeds with ty < 0 against 0.1% with ty > 0; at |ty| < 0.02 (tracks almost along
the wire grids, which are aligned from station to station) they are half of the µ- seeds. Of the seeds more than 5 ns
from the true time, 43 to 69% have a pull below 3: their standard deviation says so. The origin of the asymmetry in ty
is not understood (the toy of the time fit is symmetric).

**Spills** (250 full spills, 588 windows): 95.8% of the reconstructable primaries have a seed (541 / 565; µ- 97.6%,
protons 14 / 26), 17% of the secondaries (mostly e- below 100 MeV); 24.4 seeds per spill, no fake. Time: core sigma
1.8 ns, 71% within 2 ns, 93% within 5 ns, pull core sigma 1.13; 1.3% of the seeds have a standard deviation above
20 ns. dp/p: core sigma 0.49, 29% within 20%; charge correct 79%.

**Single interactions** (868 events in the tracker): 74% of the reconstructable primaries have a seed (833 / 1124;
µ- 86%, protons 66%, π+ 71%, π- 67%), fake rate 0.24%. Time: core sigma 1.9 ns, 92% within 5 ns. Of the 291 missed
primaries, 94 cross at most 4 stations, 33 more leave at more than 63° from z (above `triplets.max_slope` = 2 in the
bending plane) and 164 are forward particles that cross 5 or more stations, mostly in events with several forward
particles. Relaxing one cut at a time on 210 of the events (with `max_chi2_ndf` 10 then), only `max_chi2_ndf` recovers
them (42 more primaries out of 276), with 1182 fake seeds instead of 9, and the recovered seeds are wrong (y off by one
or more wire pitches, the time by tens of ns): the triplets of these particles mix wires of a neighbour. The likely
cause is groups of adjacent wires lit by two particles, which give a shifted station point and wires of both particles
to the time fit.

**Interactions that share a window** (spills): 60 of the 588 windows have matched seeds of two interactions. Over the
7910 pairs of matched seeds of different interactions in one window, the time difference is 267 ns (median; true
266 ns), the median of sqrt(sigma_a^2 + sigma_b^2) is 2.2 ns, and 94.5% of the pairs are separated by more than 3
standard deviations (94.0% by more than 5). Of the 435 pairs below 3 standard deviations, 207 are interactions less
than 10 ns apart in truth, which no time can separate; the other 210 with a true time difference all have a combined
standard deviation above 20 ns (a seed with an ambiguous time), and 18 have no true time. Pairs of the same
interaction (39,994): median difference 3.6 ns, 20% above 3 standard deviations.

**Against the requirements.**

- *A seed for every reconstructable particle*: met in the guns (98 to 100% of the primaries) and in the spills
  (95.8%), not in single interactions (74%): see above, the close forward tracks.
- *q/p within 20%*: not met: dp/p has a core sigma of 22 to 57% and 15 to 60% of the seeds are within 20%, the
  fraction falling with momentum (µ+: 47% at 500 MeV, 15% at 2 GeV). A circle through three points two stations apart
  (70 mm) has a sagitta of 0.1 mm at 1 GeV, against 0.2 mm of resolution in y and the multiple scattering of the
  targets; 20% is out of reach of three stations above about 300 MeV. The q/p of a seed is a start: its standard
  deviation (pull core sigma 0.5 to 0.9 above 250 MeV) tells the fit so. Reaching 20% needs the longer lever arm of
  the track finding.
- *t within 2 to 5 ns*: met for the core (sigma 1.4 to 2.1 ns, pulls 1.0 to 1.2); 1 to 22% of the seeds are more than
  5 ns off, about half of them with a standard deviation that says so.

**Choice of the defaults.** Three starts of the time fit (`fit.start_offsets` [0, -4, 4]): seven starts (0, ±3, ±6, ±9
mm) change the fraction within 5 ns by at most 1.4 points and the core sigma by at most 0.06 ns on 16 of the gun
samples, with more than twice the fits (measured with `max_chi2_ndf` 10). Covariance, one value per coordinate (issue
190): `covariance.sigma_x` 2 mm, `sigma_y` 0.2 mm, `sigma_tx` 0.03 and `sigma_ty` 0.01 give pulls of the matched seeds
of core sigma 0.76 to 1.25 in the four coordinates (28 of the 30 samples; e- of 250 MeV up to 1.82 and protons of 100
MeV 1.41 in ty, the multiple scattering of low momenta), against 0.03 to 0.4 with the earlier single values of 5 mm for
x and y and 0.1 for tx and ty. x and tx are about ten times less precise than y and ty: the field is along x, the wires
measure mainly y, and x comes only from the stereo views at ±5° (the table of the pulls is in "Track finding", "Choice
of the defaults"). `covariance.sigma_qop_relative` 0.5 gives q/p pulls of core sigma 0.5 to 0.9 above 250 MeV.
`max_chi2_ndf` 5 is close to the 99.73% quantile of chi2 / ndf at the typical ndf = 3 (4.7). Without the cut, the chi2 /
ndf of `seed_quality()` has a long tail (spills: median 5.3, 45% above 10), and the matched seeds within 5 ns of the
true time fall from 92 - 98% at chi2 / ndf below 3 to 77 - 87% between 3 and 5 and 55 - 60% between 8 and 10, while the
time pulls stay within 3 for about 90% (the covariance is scaled by chi2 / ndf); above 50 most seeds of the single
interactions are fakes. Against the earlier default 10, the cut at 5 costs 0 to 1.3 points of primary efficiency in the
guns, 0.7 in the spills and 2.1 in the single interactions, and gains 2 to 4.5 points of seeds within 5 ns (core sigma
0.05 to 0.27 ns smaller), with 24 gun fakes instead of 69 and 15 fakes of the single interactions instead of 24. The
study material is outside the repository (issue 189).

### Tests

- `tracker_seed_finder` (standalone, `tests/standalone/seeding`): groups of adjacent wires; the point of two views
  and its stereo covariance (exact); the point of three views; ghosts of two particles removed by the third view, a
  missing third view flagged, and the ghost of three particles that no view removes; the bending frame of the field;
  circle, p_T and sign of q/p on constructed triplets (mirror, reversed field, dip, straight); the time of a constructed
  track from exact TDCs (exact to 1e-6 ns) and on smeared toys; the window cut; the order of the output for shuffled
  inputs.
- `tracker_seed_builder_config` (same folder): the global built in a context with `sand::geoinfo`; the values of the
  reference read into its settings, other values, every key required, invalid values (`std::invalid_argument`),
  `min_wires` 6 refused and 7 accepted.
- `seed_quality` (standalone, `tests/standalone/kalman_engine`): `kalman::seed_quality()` alone on a constructed track
  of nine wires: exact TDC give chi2 = 0 and ndf = 3; TDC shifted by known amounts give their chi2 (1, 4 + 9,
  (1 mm / v_d / sigma_t)^2, and 9 for the time of the seed late by sigma_t); TDC written from the unsigned distance
  fit wires on both sides of the track; the seed conversions; the errors (6 hits, a key outside the store, a hit
  twice, a state not finite, a bad direction, an unbound session); the failures of the data, returned as a status
  without an exception: a state too steep and a state that curls before the wires (`propagation_failed`), a TDC that
  is not finite (`residual_not_finite`, the reason naming the hit), with chi2 NaN and ndf 0.
- `kalman_session` (`tests/standalone/kalman`): `session::propagate_in_field()` ignores the material of the session
  and accepts the massless hypothesis.
- `tracker_validation` (`tests/standalone/validation`): residuals, pulls, dp/p and charge of a seed.
- `412_tracker_seed_finder`, `413_tracker_seed_finder_rerun` and `412_tracker_seed_validation_output` (framework):
  digitization, hit builder, slicer and seed finder on the first three events of the test sample of the image; the seeds
  agree with an independent check (hits in their window, finite state, positive diagonal covariance, time in the window;
  ndf >= 1, ndf = hits - 6, `seed_quality()` recomputed with a session of the engine ok and its chi2 and ndf equal bit
  for bit, chi2 / ndf within `max_chi2_ndf`), are written to ROOT; a second run of the chain and the seeds read back
  from the ROOT file are identical bit for bit; the validation of the seeds runs on them and finds no seed whose
  quality fails (`seeds.quality_failures` 0).

## Track finding

From the seeds of each time window, the track finder collects all the hits of each track, upstream and downstream of
its seed, and fits them with the DAF of the Kalman engine. Its output is the `sand::tracker::tracks` of the final fit
(issue 190, step 18a). The finder has a common part and an algorithm-specific step behind a narrow interface: this
section describes the first algorithm, a road around the seed and the DAF; the combinatorial Kalman filter (step 18b)
will plug into the same `algorithm` key.

### Module

`sand::tracker::tracker_track_finder` (`src/processes/tracker/track_finder/`) reads the hits, the windows of
`sand::tracker::spill_slicer` and the seeds of `sand::tracker::seed_finder`, and produces the tracks. The common part
is in `finding.hpp`, the step "road_daf" in `road_daf.hpp`, both usable without the framework; the propagations and
the fits use a session of `sand::tracker::kalman::engine` (field, material model, calibration, DAF settings: the
finder has no copy of them).

```json
{
  "sand::tracker::tracker_track_finder" : {
    "algorithm" : "road_daf", "direction" : "along", "road_sigmas" : 3.0, "road_time_tolerance" : 10.0,
    "max_missing_stations" : 2, "road_passes" : 2, "road_first_stations" : 6, "used_weight" : 0.5, "min_wires" : 7,
    "max_chi2_ndf" : 5.0, "max_used_fraction" : 0.2, "max_iterations" : 2, "allow_shared_hits" : false
  },
  "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges", "seeds" : "tracker_seeds" },
  "prods" : { "tracks" : "tracker_tracks" }
}
```

Every key is required; a missing key, a wrong type or a value out of range stops the job at configuration with
`std::invalid_argument`. The ranges:

| key | range | meaning |
|---|---|---|
| `algorithm` | "road_daf" | the algorithm-specific step |
| `direction` | "along", "against" | direction of the fits with respect to the motion |
| `road_sigmas` | > 0 | distance gate, in standard deviations of the prediction |
| `road_time_tolerance` | >= 0 | tolerance of the time gate |
| `max_missing_stations` | >= 0 | consecutive stations without a gated hit that stop a road |
| `road_passes` | >= 1 | roads and fits per seed |
| `road_first_stations` | >= 0 (> 0: `road_passes` >= 2) | stations of the first road per side; 0: all |
| `used_weight` | [0, 1) | least weight of an assigned hit |
| `min_wires` | >= 7 | least number of assigned wires |
| `max_chi2_ndf` | > 0 | largest chi2 / ndf of an accepted track |
| `max_used_fraction` | [0, 1] | largest fraction of used hits of a seed that is tried |
| `max_iterations` | >= 1 | passes over the seeds (1: no reseeding) |
| `allow_shared_hits` | bool | whether a used hit stays available to later candidates |

The values, units and justifications are in the reference configuration `config/tracker/tracker_track_finder.json`
(the measurements are in "Validation" and "Choice of the defaults"):

<!-- reference table: tracker_track_finder -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `algorithm` | "road_daf" | - | The only algorithm-specific step until the combinatorial Kalman filter (step 18b). |
| `direction` | "along" | - | The fit along the motion. Choosing the direction from the hits, for the tracks that stop in the tracker, is step 20. |
| `road_sigmas` | 3.0 | - | The 99.73% quantile (3 sigma) of the position predicted across the wire, a Gaussian of one degree of freedom. Measured, issue 190: 2 changes the efficiency by 0.2 points. |
| `road_time_tolerance` | 10.0 | ns | About 3 sigma of the 3.5 ns time resolution: the margin of the spill slicer (issue 188) and the window tolerance of the seeds. |
| `max_missing_stations` | 2 | stations | Hand-chosen: every station has three views, so a particle that crosses it leaves hits there unless a dead time hides them. Measured, issue 190: 3 changes the efficiency by 0.3 points. |
| `road_passes` | 2 | - | One short road from the seed and one over the whole tracker from its fit, the least that road_first_stations allows. Measured, issue 190: 3 changes 1 primary of 1124. |
| `road_first_stations` | 6 | stations | The seed station and 5 on each side. Measured, issue 190, with the per-coordinate seed covariance: against 4 it loses no primary of the single interactions (849 of 1124 in both) and 1 of 565 in the spills, and lowers the clones by 6.6 points in the single interactions and 2.5 in the spills. 2 and 3 stations do not measure q/p well enough; 8 and 10 lose the particles that scatter or curl in the first stations; 0, the whole tracker from the seed, loses 11 points: the q/p of a seed is known to about 100% (docs/tracker/pattern_recognition.md, section Track finding, Choice of the defaults). |
| `used_weight` | 0.5 | - | The weight of a hit (the sum of the DAF weights of its two sides) is the probability that it belongs to the track; above 0.5 it is more likely on the track than not. |
| `min_wires` | 7 | wires | 6 parameters + 1: the least number of wires for ndf >= 1, also the least value accepted, as for the seeds. |
| `max_chi2_ndf` | 5.0 | - | Above the 99.73% quantile of chi2 / ndf at the smallest ndf (3.0 at ndf = 7), with room for the pion hypothesis on other particles; the scale of the cut of the seeds (issue 189). Measured, issue 190: from 3 to 10 the efficiency and the clone rate change by at most 0.2 points. |
| `max_used_fraction` | 0.2 | - | Measured, issue 190: against 0.5, 3.5 points fewer clones in the single interactions and 3.0 in the spills, with the same efficiency (a seed with some hits of an accepted track mostly gave a clone of it); below 0.2 the clones change by less than 0.5 points and at 0 the efficiency falls by 0.4 points. A seed of an accepted track has all its hits used, a seed of a neighbour shares a group of adjacent wires (3 of its 9 wires). |
| `max_iterations` | 2 | - | One reseeding on the free hits: 3 points of efficiency in the single interactions. Measured, issue 190: a third pass finds 1 more primary of 1124. |
| `allow_shared_hits` | false | - | A hit belongs to one track. Measured, issue 190: true gives more clones and fakes and no more efficiency. |
<!-- end of reference table -->

The only numeric literals of the finder that are not keys are the fit hypothesis, the pion (211,
`tracker_track_finder::s_fit_hypothesis`: not a key, because choosing the hypothesis of a track is the particle
identification, a later step) and, in the seed building, a midpoint (0.5), the three points of a triplet and the angle
under which two wires are parallel (1e-6 rad).

**Seeds of the reseeding.** The reseeding builds its seeds with the global `sand::tracker::seeding::seed_builder`, the
one of the seed finder: the same settings and the same station layout, configured once in `globals`. It builds the
seeds that the seed finder would build on the same hits. The finder has no seed settings of its own, and gets the
global in its `configure()`. A job with the track finder must therefore list `"sand::tracker::seeding::seed_builder"`
in `globals`, with every key of its reference `config/tracker/seed_builder.json` (table in "Seeds", "Module"), even
without the seed finder. Without it the track finder fails at configuration with the message of ufw
`Caught exception during configuration of task sand::tracker::tracker_track_finder: [json.exception.out_of_range.403]
key 'sand::tracker::seeding::seed_builder' not found` ([Configuration of the chain](configuration.md), section "The
global of the seeds").

### Common part

`sand::tracker::finding::find_tracks()`, window by window, on the hits of the window
(`sand::tracker::hits_per_window()`):

1. **Order.** The seeds of the window are tried by chi2 / ndf of `kalman::seed_quality()`, increasing; then ndf,
   decreasing (more hits for the same quality); then by the keys of their hits and their position in the collection,
   so that the order does not depend on the seeder's output order of equal seeds (`order_seeds()`). A seed with ndf < 1
   or a chi2 that is not a number goes last.
2. **Used hits.** A seed with more than `max_used_fraction` of its hits used by accepted tracks is skipped. Otherwise
   the algorithm step runs on the free hits of the window (all of them with `allow_shared_hits`).
3. **Acceptance.** The weight of a hit in a fit is the sum of the DAF weights of its two side candidates: the
   probability that it belongs to the track, whatever its side. A hit within about 0.2 mm of its wire splits its weight
   about evenly between the sides, so the larger side alone would drop it; on 200 single interactions the two rules
   differ on 0.09% of the hits of the output tracks (median 0.02 mm from the wire, 90% within 0.19 mm). A candidate
   whose DAF outcome is ok is reduced to its assigned hits (weight above `used_weight`) and refitted with the same
   prior, starting from its weights (`prune_and_refit()`); it is accepted if the refit is ok, has at least `min_wires`
   distinct wires among its assigned hits, and chi2 / ndf at most `max_chi2_ndf` (`judge()`). All the hits of the
   accepted track become used. The hits with a low weight in the first fit are not in the track and stay free: the
   output tracks contain only their assigned hits, so that two tracks never hold the same hit without
   `allow_shared_hits`.
4. **Iteration.** After all the seeds of the window, new seeds are built on the free hits by exactly the code of the
   seed finder (`seed_builder::build()` of the global) and tried in the same way, up to
   `max_iterations` passes in all. A pass that accepts no track ends the search.

**Output.** One `sand::tracker::track` per accepted candidate, in the order of the windows and of acceptance:
the fit with the pion hypothesis (211) and the direction `direction`, converted with `kalman::to_tracker_track()`.
The track has no field of the finder: the iteration and the seed of a track are not stored. The module logs, per
event, the counters of the job: seeds tried, skipped for their used hits, without a candidate, fits failed, too few
wires, above the chi2 cut, accepted and new seeds per iteration.

**Interface of the algorithm step** (`finding::algorithm_step`, a `std::function`, no class hierarchy): in, one seed,
the hits of its window with the flag of the free ones, and the session; out, a candidate (a Kalman track with its
sites, the DAF outcome, the prior and the direction of the fit) or nothing. Everything else (order, used hits,
acceptance, iterations, output) is common.

### Algorithm: road and DAF

`sand::tracker::finding::road_daf()`:

1. **Road.** From the seed state with its covariance (`kalman::to_kalman_state(seed)`), the state is propagated plane
   by plane, downstream and upstream, with the session (field, material, pion), only to the planes that have free
   hits (`build_road()`). Each hit of the plane passes two gates and then gives its two side candidates to the site of
   the plane:
   - distance: |c| <= rho r_max + `road_sigmas` sqrt(H C H^T), with c the signed distance of the predicted crossing
     from the wire in the wire plane and H its derivative (`kalman::wire_position()`, the coordinate the wire
     measures), C the covariance of the predicted state, r_max the maximum drift radius and rho = sqrt(1 + t_n^2),
     t_n the slope of the track across the wire (a drift radius r is the distance rho r in the wire plane);
   - time: the crossing-time interval of the hit (`hit::t()`, earliest to latest) within `road_time_tolerance` of the
     predicted time.

   A direction stops when a propagation fails, after more than `max_missing_stations` consecutive stations without a
   gated hit, at the end of the tracker, or, for the first road, after `road_first_stations` stations (the seed
   station included).
2. **DAF.** The sites of the road, ordered along the motion (or against it, `direction`), are fitted by the DAF of the
   engine (`session::fit()`), with the seed as prior moved with its covariance to the first site of the fit order:
   far from the first site, the covariance that the final pass of the DAF inflates (`final_prior_scale`) would be
   transported over that distance in every pass, and the smoother loses positive definiteness there.
3. **Next roads.** With `road_passes` 2 (the reference) the road is made again from the smoothed states of the fit (each
   becomes the current state when the walk reaches it, with the narrow covariance of the fit), over the whole tracker,
   and fitted again with, as prior, the smoothed state of the previous fit closest to the new first site. A road with
   the same hits as the previous one ends the passes (the fit would be the same); a failed fit ends them, keeping the
   last successful fit.

The wire lookup, `kalman::to_wire_geometry()` and `kalman::wire_time()` are those of the engine: there is no second
measurement model.

**Why the first road is short.** The first version fitted a road of the whole tracker from the seed. On 100 single
interactions, 695 of 814 DAF fits failed and the primary efficiency was 42% with 74% of the primaries seeded; on 1 GeV
µ+, 184 fits of about 400 failed, all on the positive definiteness of the smoothed covariance in the final pass. Two
causes, both in the prior:

- the seed covariance of then (5 mm and 0.1 for every coordinate) is wide against the true errors of the seeds (ty error
  about 0.009); with 1 mm and 0.02 the failures of the µ+ fall from 184 to 3, and those of the 200 MeV protons from 332
  to 30;
- q/p of a seed is known to about 100% (a triplet has a short lever arm): on a 1 GeV π+ the seeds had q/p from
  -0.0002 to +0.0020 /MeV against a true +0.00088. Moved 1.5 m upstream to the first site, the prior has sigma_y
  about 190 mm and sigma_ty 0.26, and the DAF converges to a wrong curvature (q/p about 0.0003) that fits 10 to 20 of
  the 150 sites; the rest of the hits seed other tracks, clones of the same particle.

A first road of a few stations around the seed measures q/p well enough (the sagitta of a 1 GeV/c track in 0.6 T is
about 5 mm over 0.5 m) to make the road and the fit of the whole track; the final pass of the DAF inflates every prior,
so the hits of the first fit are not counted twice. The development steps, on the first 300 single interactions
(380 reconstructable primaries) and 300 π+ of 1 GeV, seed covariance 1 mm and 0.02, `max_iterations` 10:

| road and prior | interactions: primary eff. | clone rate | π+ 1 GeV: primary eff. | clone rate |
|---|---|---|---|---|
| whole tracker from the seed, one pass | 59.2% | 34.0% | 93.9% | 31.2% |
| whole tracker, then from the fit with the fit as prior | 60.3% | 32.3% | 94.6% | 30.5% |
| first road 4 stations, then the whole tracker, seed as prior | 73.9% | 37.5% | 96.3% | 25.4% |
| the same, and the fit as prior of the second fit (the code) | 74.2% | 36.5% | 96.3% | 24.3% |
| first road 8 stations, then the whole tracker, seed as prior | 71.8% | 28.0% | 95.6% | 20.1% |

The scan of `road_first_stations` with the final code is in "Choice of the defaults".

### Validation

Measured with `sand::tracker::tracker_validation` (`docs/tracker/validation.md`: association, reconstructable
particles, clones, fakes, fit quality) on the local integration of the tracker chain (issues 181, 188, 189 and 190):
digitization (`drift_fast_digi`, seed 189), `tracker_hit_builder`, the slicer (margin 10 ns), the seed finder and the
track finder. Geometry `nd_hall_with_lar_tms_sand_drift1_v2026.03.06`, uniform field 0.6 T along x. Samples: 28
particle guns of 1000 events (e±, µ±, π± and protons from 100 MeV to 4 GeV), 868 single interactions (1124
reconstructable primaries) and 250 spills (565 reconstructable primaries). The resolutions are compared with
`tracker_ideal_tracks` (issue 181: the DAF on the true hits of each particle, with its true hypothesis) on the same
events.

Every number of this section is measured with the defaults, now the values of the reference configurations: the seed
covariance per coordinate, `road_first_stations` 6 and `max_used_fraction` 0.2. The exceptions are the scans of "Choice
of the defaults", which compare configurations, and the profile of the reseeding, both marked.

**Efficiency and rates.** Efficiency of the primaries (a primary match with hit purity at least 0.5), clone and fake
rates over the tracks, mean hit purity; ranges over the guns of each species; the last column is the efficiency and
the clone rate with the earlier defaults (A, below):

| sample (guns) | primary eff. | clone rate | fake rate | purity | earlier defaults: eff. / clones |
|---|---|---|---|---|---|
| µ+ (4) | 100% | 1.2 - 4.0% | 0 | 0.99 | 100% / 4.6 - 6.9% |
| µ- (4) | 100% | 6.0 - 11.6% | 0 | 0.99 | 100% / 11.8 - 22.8% |
| π± (8) | 97.1 - 98.8% | 16.1 - 21.3% | <= 0.2% | 0.96 - 0.97 | 95.8 - 98.0% / 26 - 31% |
| protons (4) | 98.8 - 99.4% | 10.6 - 34.2% | <= 0.1% | 0.92 - 0.97 | 98.1 - 99.4% / 14 - 42% |
| e± (8) | 96.5 - 99.9% | 28.3 - 46.0% | <= 0.2% | 0.96 - 0.98 | 97.6 - 99.8% / 36 - 62% |
| single interactions | 75.4% (847 / 1124) | 24.6% | 0.1% | 0.95 | 73.8% / 35.1% |
| spills | 95.4% (539 / 565) | 22.6% | 0 | 0.99 | 95.6% / 29.1% |

The single interactions give 1736 tracks, the spills 727. The single interactions have the lowest efficiency: their
primaries share the vertex region with the other particles of the interaction (the efficiency falls with their
number, below), and a third of the missed ones leave hits in at most four stations. In the spills the efficiency does
not depend on the number of other primaries. The e- of 250 MeV have the lowest efficiency of the guns (96.5%) and the
most clones (46.0%).

**Fit of the found tracks** against the ideal tracks (the primary match, its state at the start of the track, core
sigma of residuals and pulls; found / ideal, pulls of the found tracks):

| sample | dp/p | tx [mrad] | ty [mrad] | t [ns] | pulls q/p, tx, ty, t |
|---|---|---|---|---|---|
| µ+ 1 GeV | 0.0323 / 0.0325 | 3.59 / 3.54 | 1.62 / 1.64 | 0.31 / 0.30 | 1.01, 0.97, 0.87, 1.04 |
| µ- 1 GeV | 0.0328 / 0.0325 | 3.59 / 3.54 | 1.73 / 1.71 | 0.32 / 0.30 | 1.02, 0.95, 0.93, 1.02 |
| µ- 1.5 GeV | 0.0339 / 0.0334 | 2.71 / 2.61 | 1.29 / 1.30 | 0.33 / 0.31 | 1.03, 0.95, 0.89, 1.03 |
| π+ 1 GeV | 0.0419 / 0.0389 | 3.80 / 3.85 | 1.75 / 1.77 | 0.38 / 0.36 | 1.16, 1.03, 0.95, 1.09 |
| π- 1 GeV | 0.0385 / 0.0395 | 3.76 / 3.68 | 1.71 / 1.73 | 0.37 / 0.34 | 1.13, 0.99, 0.93, 1.06 |
| protons 500 MeV | 0.0506 / 0.0444 | 4.72 / 4.49 | 2.34 / 2.25 | 0.43 / 0.37 | 1.41, 1.20, 1.22, 1.68 |
| protons 200 MeV | 0.1051 / 0.0902 | 12.06 / 8.79 | 9.77 / 4.45 | 0.83 / 0.60 | 2.78, 1.64, 2.91, 2.62 |
| spills | 0.0370 / 0.0355 | 4.80 / 4.21 | 1.99 / 1.76 | 0.42 / 0.37 | 1.05, 1.06, 1.04, 1.31 |
| single interactions | 0.0872 / 0.0708 | 8.42 / 6.13 | 4.84 / 2.83 | 0.93 / 0.60 | 1.49, 1.23, 1.40, 1.68 |

For muons and pions the found tracks are within a few percent of the ideal ones, with pulls about 1: the road and the
DAF find the hits of the ideal fit. The protons are fitted with the pion hypothesis (the ideal tracks with the true
one): energy loss and scattering are underestimated, the pulls are 1.2 to 3. The single interactions mix all the
species, with many protons. The electrons (no bremsstrahlung in the fit, issue 174) have dp/p 0.14 - 0.26 and a q/p
pull of 2.2 - 5.1.

**Efficiency in busy events** (forward primaries: polar angle at production below 63°, the `triplets.max_slope` of
the seeds, and at least 5 stations with digits), by the number of other forward primaries of the same event:

| other forward primaries | 0 | 1 | 2 | 3 | 4 or more |
|---|---|---|---|---|---|
| single interactions | 90.9% (241 / 265) | 85.3% (227 / 266) | 83.6% (168 / 201) | 79.2% (57 / 72) | 66.3% (55 / 83) |
| spills | 100% (69 / 69) | 98.4% (122 / 124) | 98.5% (133 / 135) | 97.6% (82 / 84) | 98.4% (122 / 124) |

**Missed primaries** of the single interactions (the categories of issue 189, in order: the first that applies), 277
of 1124:

| category | missed | of all primaries | main particles |
|---|---|---|---|
| at most 4 stations with digits | 94 | 8.4% | p 45, π+ 26, µ- 13 |
| backward (polar angle above 90°) | 21 | 1.9% | π+ 8, p 8, π- 4 |
| large angle (63° to 90°) | 23 | 2.0% | p 8, µ- 6, π- 4 |
| no seed, 2 or more other forward primaries | 71 | 6.3% | π+ 27, π- 21, p 14 |
| no seed, other | 58 | 5.2% | µ- 19, p 18, π+ 14 |
| a seed but no track, busy | 5 | 0.4% | π+ 3 |
| a seed but no track, other | 5 | 0.4% | π+ 3, µ- 2 |

The track finder loses 10 primaries that have a seed (0.9%); the other misses are those of the seeds (issue 189).

**Clones.** A clone is a second matched track of a particle (`docs/tracker/validation.md`). Each clone and the
primary match of its particle make a pair; the short track of the pair is the one with fewer distinct digits (it is
the clone in 57 to 70% of the pairs: a clone is not always the shorter track). The pairs were compared with the truth
of their particle (study material outside the repository; the thresholds are parameters of the study script):

- *position* of the short track along the motion (true times of its digits): before, after or inside the span of the
  long one, or overlapping it;
- *kink*: the largest angle between the true directions at consecutive plane crossings of the particle, in the span of
  the short track and in the gap between the two tracks; 50 mrad is a kink, as in issue 169. The true process of the
  trajectory points in that region (edep-sim: hadronic elastic or inelastic) and the delta rays above 1 MeV that start
  there are recorded;
- *end of range*: the particle stops in the tracker, with the stations it crosses after the short track;
- *states*: the smoothed state of the long track closest in time, propagated with material and the pion hypothesis to
  the closest site of the short track, against the state there: chi2 of the difference with the sum of the two
  covariances (six parameters), and the residuals of the hits of the short track on that state;
- *same particle*: the hit purity of the short track and the owner of its other hits.

Categories, in this order: e± (the particle is an electron or a positron); kink (above 50 mrad in the span or in the
gap); end of range (the particle stops within 3 stations after the short track); other, of which those with
compatible states (chi2 probability above 0.01) are merge candidates. N = 3 stations for the end of range: for the
stopping particles without a kink the number of stations crossed after the short track peaks at 0 and 1 (protons of
the guns: 144 of 239) and is flat from 4 on, with a tail of 10 or more (53 of 239), the particles that stop far from
the short track.

| sample | pairs | e± | kink (below 400 MeV/c) | end of range | other (compatible) | main particles |
|---|---|---|---|---|---|---|
| single interactions | 427 | 14% | 37% (27%) | 2% | 47% (15%) | π+ 29%, p 21%, π- 18% |
| spills | 164 | 4% | 38% (27%) | 2% | 57% (26%) | µ- 82%, p 8%, µ+ 6% |
| µ± guns (8) | 510 | 1% | 5% (0) | 0 | 94% (22%) | µ- 82%, µ+ 17% |
| π± guns (8) | 2621 | 2% | 47% (14%) | 2% | 49% (12%) | π- 45%, π+ 39%, p 11% |
| proton guns (4) | 1169 | 0.4% | 59% (27%) | 13% | 27% (4%) | p 98% |
| e± guns (8) | 5146 | 99.9% | | | | e-, e+ |

The percentages are of the pairs; in brackets, the part of the kinks with the true momentum in the region below 400
MeV/c, and the part of the others with compatible states. The end-of-range pairs are protons (78 to 100%, fitted as
pions). The maximum angle (span or gap) of the pairs that are not e± is spread over all values in the interactions
(single interactions: 18% below 10 mrad, 25% from 10 to 30, 13% from 30 to 50, 23% from 50 to 200, 20% above 200)
and small for the muons (61% below 10 mrad, 5% above 50).

**Kinks against the tracks without a clone.** Multiple scattering alone gives angles above 50 mrad between two
crossings at low momentum. The same angle on the primary match of the particles without a clone (its whole span,
longer than the region of a pair) separates the two; fraction above 50 mrad, pairs / tracks without a clone, by true
momentum in the region:

| sample | below 400 MeV/c | 400 - 1000 MeV/c | above 1000 MeV/c | all |
|---|---|---|---|---|
| single interactions | 64% / 59% | 30% / 17% | 14% / 3% | 43% / 26% |
| spills | 68% / 56% | 28% / 10% | 11% / 1% | 39% / 9% |
| µ± guns | - | 9% / 1% | 3% / 0% | 5% / 0% |
| π± guns | 58% / 58% | 47% / 12% | 43% / 5% | 48% / 15% |
| proton guns | 69% / 54% | 50% / 33% | 58% / 6% | 60% / 27% |

Above 1 GeV/c the kinks are 5 to 11 times more frequent in the pairs than in the tracks without a clone, from 400
MeV/c to 1 GeV/c 1.5 to 4 times (muons 9), and they are hadronic scatterings: above 400 MeV/c a hadronic elastic or
inelastic point of the particle is in the region in 98% of these pairs of the pion guns, 86% of the protons and 80%
of the single interactions (mostly elastic); in the spills, 41% (the rest are muons). Below 400 MeV/c the
two are as frequent: the 50 mrad there is the multiple scattering of low momenta, not a cause that the pairs have and
the other tracks do not.

**What the clones are, and what each category points to.**

- **e±** (all the pairs of the e± guns, 14% in the single interactions): the electrons, fitted as pions without
  bremsstrahlung, lose their hits to the radiation. Issue 174 (electron hypothesis and bremsstrahlung).
- **Kink above 400 MeV/c** (10 to 33% of the pairs of the hadrons and of the single interactions; 5% for the muons,
  without a hadronic point): a hadronic scattering ends the road or the fit, and the rest of the particle is another
  track. Step 34 (kinks).
- **Kink below 400 MeV/c** (14 to 27%; protons and pions in the interactions, the µ- that slow down in the spills):
  low-momentum tracks whose angles between crossings are those of the tracks without a clone; what separates them
  from the tracks that are found whole is not identified by this study. The pion hypothesis underestimates the
  scattering and the energy loss of the protons, so the hypothesis (step 20) is the likely candidate, not checked.
- **End of range** (2% in the interactions and the spills, 13% of the protons): stopping protons fitted with the pion
  hypothesis along the motion, whose last stations are another track. Step 20 (direction and hypothesis of the
  stopping tracks).
- **Other with compatible states** (4 to 26% of the pairs; 22% of the muons): the long state propagated to the short
  track agrees with it within the two covariances: merge candidates, for a merging of the tracks or an extension of
  the road of a track over the free hits in the finder. Not implemented.
- **Other, incompatible** (23 to 72% of the pairs; most of the muons): the short track lies inside the span of the
  long one or overlaps it (81 to 95%), has 18 to 25 hits against 57 to 111 (medians), and its hits are 8 to 17 sigma
  (medians) off the state of the long track there (1.6 to 6.8 for the compatible ones): two different fits of hits
  of one particle in the same stations, not a segment beyond its end. No kink above 50 mrad, and not at the end of
  range; their cause is not identified by this study.

**Matching.** The pairs are pairs of one particle: the short track has a hit purity below 0.7 in 0 to 3.3% of the pairs,
and the second owner of its hits is a descendant of the particle (mostly a delta ray) with at least 30% of the hits in
at most 1.3%. A particle owns the hits of its own deposits only (no folding of the secondaries into their parent), so a
delta ray does not join a segment to its parent; the rules of the matching do not make the clones. The delta rays above
1 MeV are in the region of 5 to 68% of the pairs that are not e± (muons 68%), but the control has no such count, so
their part is not measured.

**The degeneracy of time and position** of drift tubes was the first guess: with the track time wrong by δt every
radius changes by v_d δt, and a track shifted sideways by as much fits the wires on one side, so that the DAF drops
the other side and the dropped hits give a second track. It was tested on the clone pairs with the truth of every hit
(time pull of each track, true side of its hits; earlier defaults A): it exists (the tracks off by more than 1 ns have
radii smaller than the true ones by v_d times the time error) but explains a quarter of the clones of the µ- of 1.5 GeV
and 1 to 5% elsewhere (2% in the single interactions). A restart of the fit with another time is therefore not a fix;
the categories above are.

**Weight of a hit.** The sum of the side weights and the larger side alone assign the same hits except for 19 of the
22 133 hits of the output tracks on 200 single interactions (0.09%), with a median drift radius of 0.02 mm and 90%
within 0.19 mm. After the refit of the assigned hits, 0.9% of the hits of the output tracks have a weight of at most
`used_weight`: they stay in the track and used.

**Quality of the seeds.** On the 30 samples, 0 seeds of the reseeding are dropped because `kalman::seed_quality()`
fails, and 0 stored seeds of the seed finder fail it (`seeds.quality_failures` of the seed validation).

**Time.** Release build, one core of an otherwise idle machine, log level warn; the time of the track finder is the
difference between the whole chain (digitization to track finder) and the same chain without it, mean of two runs (they
agree within 6%, the spills with A within 12%); A is set by its keys on the same build, in the same session:

| sample | chain up to the seeds | track finder | track finder, `max_iterations` 1 | track finder, A |
|---|---|---|---|---|
| 300 single interactions | 220 ms / event | 102 ms / event | 17 ms / event | 115 ms / event |
| 250 spills | 77 ms / spill | 68 ms / spill | 40 ms / spill | 58 ms / spill |
| 1000 π+ of 1 GeV | 24 ms / event | 27 ms / event | 20 ms / event | 28 ms / event |
| 1000 µ- of 1 GeV | 16 ms / event | 20 ms / event | 18 ms / event | 20 ms / event |

In the single interactions the second pass (the reseeding) costs most of the time, although it tries few seeds: it runs
the same `build_seeds` as the seed finder on every triplet of the free hits. The reseeding finds 3 points of efficiency
(`max_iterations`, below). Against A, the defaults take 11% less in the single interactions and the same in the guns; in
the spills 15% more here, but 2% less in an earlier session of the same comparison (53 against 55 ms), so the difference
there is within the spread of the measurement.

**Where the time of the reseeding goes** (earlier defaults A). callgrind, 40 single interactions, RelWithDebInfo,
instructions:

| part | `max_iterations` 1 | `max_iterations` 2 |
|---|---|---|
| whole job | 174.1 G | 208.8 G |
| seed finder (`seed_finder::run`) | 151.9 G | 151.9 G |
| track finder: roads and DAF fits | 14.0 G | 14.6 G |
| track finder: reseeding (`seeding::build_seeds` on the free hits) | 0 | 34.1 G |
| time fits of a seed (`seeding::fit_seed`): calls | 35 183 | 35 183 + 8 358 |

The second pass costs the seeding of the free hits, not the roads: the reseeding runs the same `build_seeds` as the
seed finder, at the same cost per fit (4.1 million instructions against 4.3), on every triplet of the free hits. The
first pass looks cheap per seed because its seeds come from the seed finder, outside the track finder. In a fit, 82 -
85% of the instructions are `propagate_in_field`: about 13.5 evaluations of the chi2 per fit, each propagating the
seed from its plane to every wire separately (about 15 propagations per evaluation).

A prototype chained the propagations of an evaluation along z (from the seed plane to the nearest wire, then from
there to the next) and composed the Jacobians. On the seed finder alone (40 single interactions) it lowers
`build_seeds` from 90.3 G to 64.3 G instructions (-29%): the propagations fall by 43%, the products of the Jacobians
add 5 G. It changes the seeds: the Runge-Kutta steps are shorter, which moves the curved states of the fit (up to tens
of mm in x for low momenta), and 2.2 - 5.5% of the seeds get other hits (seed finder, 6 samples). Some of the fitted
states then fail the propagation of `kalman::seed_quality()`, which then threw (it now returns the status
`propagation_failed`, and the seed is dropped). Not proposed: it saves less than a third of the seeding, in the seed
finder and in the reseeding alike, and changes the seeds of the seed finder. The cost is the number of triplet fits,
so a larger gain needs fewer fits (fewer triplets of the free hits, or fewer starts and iterations per fit), a change
of the seeding left to a later issue.

### Choice of the defaults

The defaults, now the values of the reference configurations (`config/tracker`), were chosen on scans of
configurations. Three configurations appear: **A**, the earlier defaults (seed
covariance 5 mm for x and y and 0.1 for tx and ty, `road_first_stations` 4, `max_used_fraction` 0.5); **B**, A with
the seed covariance 1 mm and 0.02, closer to the true errors of the seeds (see "Why the first road is short"); **PC**,
A with the seed covariance per coordinate (2 mm, 0.2 mm, 0.03, 0.01), now the default. The numbers of the defaults
are those of "Validation".

**Scans** (configuration B, one key changed; single interactions: primary efficiency, clone rate, fake rate; spills:
primary efficiency, clone rate):

| configuration | interactions: efficiency | clones | fakes | spills: efficiency | clones |
|---|---|---|---|---|---|
| B (A otherwise) | 75.8% | 35.3% | 0.4% | 95.6% | 28.6% |
| `max_iterations` 1 | 72.7% | 32.1% | 0.3% | 95.6% | 25.6% |
| `max_iterations` 3 | 75.9% | 35.5% | 0.4% | 95.6% | 28.6% |
| `max_iterations` 4 | 75.9% | 35.5% | 0.4% | 95.6% | 28.6% |
| `road_passes` 1, `road_first_stations` 0 | 63.6% | 32.4% | 1.7% | 93.8% | 22.9% |
| `road_passes` 2, `road_first_stations` 0 | 64.9% | 31.0% | 2.2% | 93.8% | 19.9% |
| `road_passes` 3 | 75.9% | 35.2% | 0.3% | 95.6% | 27.9% |
| `road_first_stations` 2 | 68.7% | 51.4% | 0.4% | 92.9% | 39.0% |
| `road_first_stations` 3 | 75.0% | 39.8% | 0.4% | 95.6% | 31.0% |
| `road_first_stations` 5 | 75.4% | 31.9% | 0.2% | 95.4% | 27.0% |
| `road_first_stations` 6 | 75.5% | 28.9% | 0.1% | 95.2% | 26.9% |
| `road_first_stations` 8 | 73.3% | 25.9% | 0.3% | 95.0% | 25.3% |
| `road_first_stations` 10 | 73.0% | 24.7% | 0.2% | 95.0% | 23.2% |
| `road_sigmas` 2 | 75.6% | 34.6% | 0.3% | 95.6% | 29.0% |
| `max_missing_stations` 3 | 75.5% | 35.5% | 0.5% | 95.6% | 29.0% |
| `allow_shared_hits` true | 75.3% | 38.6% | 0.7% | 95.6% | 32.6% |

- `max_iterations`: the reseeding on the free hits finds 35 more primaries (3.1 points) in the single interactions; a
  third pass finds 9 more tracks (1 primary) and nothing in the spills, a fourth nothing. Kept at 2.
- `road_passes`: the second road, from the fit, is what finds the tracks (0 stations: a whole-tracker road from the
  seed); a third pass changes 1 primary. Kept at 2.
- `road_first_stations`: the efficiency is highest at 4 (2 and 3 stations do not measure q/p well enough, 8
  and 10 lose the particles that scatter or curl in the first stations); a longer first road gives fewer clones, which
  are mostly the interleaved splits of one particle described above. On the guns, 5 and 6 stations keep the efficiency
  and lower the clones (π+ 1 GeV 25.2% at 4, 21.5% at 5, 20.6% at 6; µ- 1.5 GeV 15.9%, 12.4%, 13.8%). With B, 6
  trades 0.3 points of efficiency in the single interactions (4 primaries of 1124, 2 of 565 in the spills) for 6
  points fewer clones; with the per-coordinate seed covariance it loses no primary of the single interactions (the
  cuts of the acceptance, below): 6 is the default.
- `road_sigmas` 2 and `max_missing_stations` 3 change the efficiency by less than 0.3 points. Kept.
- `allow_shared_hits`: on the single interactions the shared hits give more tracks (2245 against 2149), more clones
  and fakes, and 0.5 points less efficiency (the first track takes the hits, the later candidates of the same particle
  pass the cuts with them). Kept false.
- Seed covariance 1 mm and 0.02 (B) against A: +2.0 points of efficiency in the single interactions, +0.2 to +1.1
  for pions, fewer µ clones (µ- 1.5 GeV 15.9% against 22.8%), the same in the spills. The seed pulls (below) do not
  support 1 mm and 0.02 either: the default is one value per coordinate.

**Seed covariance.** The pulls of the seeds (seed finder alone, its validation of issue 189, 28 guns, single
interactions and spills; core sigma of a Gaussian fit, ranges over the samples) show whether a covariance matches the
errors of the seeds: a width of 1 means the prior neither over- nor under-weights the seed. The errors are not the same
in x and y: the wires measure y (the views at 0 and ±5° stereo), so x is known to about sigma_y / sin(5°). The core
residuals of the seeds are 1.6 - 2.5 mm in x (single interactions 2.07), 0.16 - 0.26 mm in y (0.20), 0.024 - 0.055 in
tx (0.037), 0.0076 - 0.016 in ty (0.011).

| covariance (x, y, tx, ty) | pull x | pull y | pull tx | pull ty |
|---|---|---|---|---|
| A, defaults: 5 mm, 5 mm, 0.1, 0.1 | 0.32 - 0.41 | 0.03 - 0.04 | 0.24 - 0.37 | 0.08 - 0.11 |
| B: 1 mm, 1 mm, 0.02, 0.02 | 1.58 - 2.07 | 0.16 - 0.20 | 1.22 - 1.84 | 0.38 - 0.54 |
| PC, per coordinate: 2 mm, 0.2 mm, 0.03, 0.01 | 0.79 - 1.03 | 0.79 - 1.19 | 0.81 - 1.23 | 0.76 - 1.41 |

The PC row is measured on the 30 samples without the e- of 250 MeV (x 1.25, y 1.30, tx 1.82, ty 1.62: multiple
scattering); the largest in ty is the protons of 100 MeV (1.41). With PC the half widths of the central 68% are 0.77 to
1.41, except y in the e- guns of 2 and 4 GeV (1.37, 1.93) and the e- of 250 MeV (2.1 to 6.2). One value for x and y
cannot give pulls near 1 in both: B is too narrow in x and tx and ten times too wide in y. The track finder with PC
(efficiency of the primaries / clone rate / fake rate, ranges over the guns of each species; the hit purity of the guns
is 0.92 - 0.99 in all three, that of the single interactions and spills is the fourth value):

| sample | A | B | PC |
|---|---|---|---|
| µ+ (4) | 100% / 4.6 - 6.9% / <= 0.1% | 100% / 2.9 - 5.2% / 0 | 100% / 3.4 - 5.6% / <= 0.1% |
| µ- (4) | 100% / 11.8 - 22.8% / 0 | 100% / 7.8 - 15.9% / 0 | 100% / 7.2 - 12.5% / 0 |
| π± (8) | 95.8 - 98.0% / 26 - 31% / <= 0.5% | 96.9 - 98.9% / 25 - 28% / <= 0.2% | 97.0 - 98.9% / 24 - 28% / <= 0.3% |
| p (4) | 98.1 - 99.4% / 14 - 42% / <= 0.3% | 98.8 - 99.7% / 15 - 42% / <= 0.1% | 98.8 - 99.8% / 16 - 42% / <= 0.1% |
| e± (8) | 97.6 - 99.8% / 36 - 62% / <= 0.2% | 98.1 - 99.9% / 35 - 64% / <= 0.4% | 98.3 - 99.9% / 36 - 65% / <= 0.2% |
| single interactions | 73.8% / 35.1% / 0.2% / 0.951 | 75.8% / 35.3% / 0.4% / 0.951 | 75.5% / 35.1% / 0.5% / 0.951 |
| spills | 95.6% / 29.1% / 0 / 0.987 | 95.6% / 28.6% / 0 / 0.988 | 95.6% / 29.3% / 0 / 0.987 |

PC and B give the same rates within the differences between samples (single interactions: 849 against 852 primaries
of 1124), both better than A. PC is the default: the keys `covariance.sigma_x` 2 mm, `sigma_y` 0.2 mm, `sigma_tx`
0.03 and `sigma_ty` 0.01 of the seed finder and of the reseeding replace `sigma_position` and `sigma_slope`, the values
with pulls near 1. The seeds are the same except their covariance.

**Cuts of the acceptance, and the first road with the per-coordinate covariance.** One key at a time, then with the
covariance PC (above); 8 guns (µ+ 1 GeV, µ- 1.5 GeV, π+ 1 GeV, π- 500 MeV, protons 200 and 500 MeV, e- 1 GeV, e+ 500
MeV), the single interactions and the spills; Release build, A otherwise. Single interactions:
efficiency of the primaries / clone rate / fake rate; spills: efficiency / clone rate; guns: clone rate (ranges over
the two guns of a species; f: `road_first_stations`, u: `max_used_fraction`):

| configuration | interactions | spills | µ- 1.5 GeV | π | protons | e± |
|---|---|---|---|---|---|---|
| A | 73.8% / 35.1% / 0.2% | 95.6% / 29.1% | 22.8% | 25.9 - 27.0% | 21.1 - 41.5% | 43.3 - 43.6% |
| `max_chi2_ndf` 3 | 73.9% / 35.0% / 0.2% | 95.6% / 28.8% | 22.6% | 25.3 - 26.8% | 20.7 - 41.1% | 43.0 - 43.1% |
| `max_chi2_ndf` 4 | 73.8% / 35.1% / 0.2% | 95.6% / 29.1% | 22.8% | 25.8 - 27.0% | 21.1 - 41.4% | 43.1 - 43.5% |
| `max_chi2_ndf` 7 | 73.8% / 35.2% / 0.2% | 95.6% / 29.2% | 22.8% | 25.8 - 27.2% | 21.2 - 41.5% | 43.3 - 43.6% |
| `max_chi2_ndf` 10 | 73.8% / 35.3% / 0.2% | 95.6% / 29.2% | 22.8% | 25.8 - 27.2% | 21.2 - 41.5% | 43.3 - 43.6% |
| `max_used_fraction` 0 | 73.4% / 31.3% / 0.2% | 95.6% / 26.4% | 21.2% | 21.4 - 23.0% | 16.9 - 33.0% | 38.5 - 40.1% |
| `max_used_fraction` 0.1 | 73.7% / 31.2% / 0.2% | 95.6% / 26.2% | 21.0% | 21.6 - 23.3% | 17.5 - 33.7% | 38.8 - 40.1% |
| `max_used_fraction` 0.2 | 73.8% / 31.6% / 0.2% | 95.6% / 26.1% | 21.2% | 22.4 - 24.0% | 18.3 - 34.3% | 39.5 - 40.7% |
| `max_used_fraction` 0.3 | 74.0% / 32.7% / 0.3% | 95.6% / 26.3% | 21.7% | 23.1 - 24.7% | 18.8 - 36.2% | 40.4 - 41.7% |
| `max_used_fraction` 0.7 | 74.2% / 41.8% / 0.2% | 95.6% / 42.7% | 23.6% | 29.9 - 39.1% | 25.3 - 47.2% | 48.2 - 53.4% |
| `max_used_fraction` 1 | 74.2% / 43.5% / 0.3% | 95.6% / 47.0% | 24.0% | 32.0 - 43.9% | 27.4 - 50.4% | 50.5 - 56.6% |
| `road_first_stations` 6 | 72.4% / 29.5% / 0.7% | 95.2% / 27.0% | 18.2% | 22.4 - 25.0% | 18.9 - 42.2% | 37.9 - 40.2% |
| PC | 75.5% / 35.1% / 0.5% | 95.6% / 29.3% | 11.8% | 25.3 - 26.7% | 20.4 - 42.1% | 44.1 - 44.2% |
| PC, u 0.3 | 75.4% / 32.8% / 0.4% | 95.6% / 27.0% | 11.0% | 22.6 - 24.6% | 18.4 - 37.0% | 41.2 - 41.9% |
| PC, u 0.2 | 75.4% / 31.7% / 0.3% | 95.6% / 26.5% | 10.6% | 21.6 - 23.7% | 17.8 - 35.3% | 40.0 - 40.7% |
| PC, u 0.1 | 75.3% / 31.1% / 0.3% | 95.6% / 25.8% | 10.4% | 21.0 - 23.2% | 17.5 - 34.5% | 39.5 - 40.3% |
| PC, f 6 | 75.5% / 28.5% / 0.2% | 95.4% / 26.8% | 11.2% | 19.2 - 24.5% | 18.2 - 41.7% | 36.8 - 39.4% |
| PC, f 6, u 0.2 | 75.4% / 24.6% / 0.1% | 95.4% / 22.6% | 9.6% | 16.3 - 21.3% | 15.6 - 34.2% | 31.4 - 35.8% |

The efficiencies of the guns change by at most 0.5 points (µ 100% in all; π 95.4 - 98.3%, protons 97.8 - 99.8%, e±
99.0 - 99.7%), the purity by at most 0.01.

- `max_chi2_ndf`: from 3 to 10 the efficiency and the clones change by at most 0.2 points. Kept at 5.
- `max_used_fraction`: below 0.5 a seed with a few hits of an accepted track is no longer tried, and its candidate was
  mostly a clone (the clones fall, the efficiency does not): 0.2 lowers the clones by 3.5 points in the single
  interactions and 3.0 in the spills, with the same efficiency; below 0.2 the gain is small and the efficiency starts to
  fall (0: -0.4 points). The default is 0.2.
- `road_first_stations` 6 against 4: with the default covariance it costs 1.4 points of efficiency in the single
  interactions (16 primaries), with PC none (849 primaries in both) and one primary of 565 in the spills; the clones
  fall by 6.6 points (single interactions) and 2.5 (spills). Likely, not checked: the longer first road needs the
  narrower prior in y and ty of PC. The default is 6, with PC.
- Together (PC, `road_first_stations` 6, `max_used_fraction` 0.2, the defaults) against A: +1.6 points of efficiency in
  the single interactions (847 against 830 primaries), one primary fewer in the spills (539 against 540), clones from
  35.1% to 24.6% (single interactions) and from 29.1% to 22.6% (spills), fakes from 0.2% to 0.1%, µ- clones from 22.8%
  to 9.6%. The clones stay above 10% except for the muons: what remains is described in "Clones" (Validation), which
  these cuts do not address.

### Limits

- **Clones are a known limit of this version.** With the defaults the clone rate is 24.6% of the tracks in the single
  interactions, 22.6% in the spills, 1.2 - 11.6% for the muon guns, 16 - 21% for the pions, 11 - 34% for the protons
  and 28 - 46% for the electrons ("Clones" in Validation). They are not merged. What they are, and where each kind
  goes: the electrons (issue 174); hadronic scatterings above 400 MeV/c, a third of the clones of the hadrons (kinks,
  step 34); low-momentum tracks with angles of multiple scattering and the stopping protons fitted as pions (the
  hypothesis and the direction of step 20); short tracks whose state agrees with the long track of the same particle,
  candidates for a merging or an extension of the road in the finder; and short tracks inside the span of the long
  one that do not agree with it, most of the muon clones, whose cause is not identified. The degeneracy of time and
  position of drift tubes makes 1 to 5% of the clones (a quarter for the µ- of 1.5 GeV).
- **Stopping tracks** are fitted along the motion like the others, with the pion hypothesis, until step 20 chooses
  the direction from the hits: the end of a stopping proton is lost by the road (the pion energy loss underestimates
  the proton's) and found again as a second track, a clone (the end-of-range clones).
- **Electrons** are fitted with the pion hypothesis and no bremsstrahlung until issue 174: they lose hits to the
  radiation and give short tracks and clones.
- **Tracks that turn back** in the field (low momentum, large angle) are not followed until step 22: the road stops
  where the propagation fails.
- **Kinks** (hadronic scattering, decays in flight) end the road, which cannot follow a change of direction of tens of
  mrad with the narrow covariance of a fit; the rest of the particle is found as another track, until step 34.
- Seeds and hence tracks need a particle moving downstream with a slope below `triplets.max_slope` (2, 63°) and at
  least three stations; backward and large-angle particles are not found (see the seeds).

### Tests

- `tracker_track_finder` (standalone, `tests/standalone/track_finder`): the distance and time gates just inside and
  just outside (exact, with `std::nextafter`), and on a track (a late hit and a wire two cells away excluded); the road
  stops at the end of the tracker, after more than `max_missing_stations` consecutive stations (and not before), at
  the station limit of the first road, and when the propagation fails; the road and the DAF fit a track along and
  against the motion, with one and two passes; a long track (52 stations) with a seed of q/p a quarter of the true
  one, known to 100%, is fitted from a short first road with every hit assigned and the q/p within 3 sigma, the second
  fit starting from the first; the order of the seeds (chi2 / ndf, ndf, keys, position, NaN and ndf < 1 last); the
  bookkeeping of used hits (sum of the side weights); the acceptance (fit failed, too few wires, chi2 cut); the
  iterations on two tracks where the second gets a seed only after the first frees its hits (one iteration finds one
  track, three find both); shared hits.
- `tracker_track_finder_config` (same folder): the values of the reference read into the settings, other values, every
  key required, invalid values, `min_wires` 6 refused and 7 accepted, `road_first_stations` above 0 with `road_passes`
  1 refused; `configure()` gets the global of the seeds, so the test runs in a context with it.
- `414_tracker_track_finder` (framework): digitization, hit builder, slicer, seed finder and track finder on four
  events of the test sample of the image, checked by an independent module (`tests/framework/414_modules`): every
  track fitted with the pion hypothesis along the motion, valid, with ndf >= 1 and chi2 / ndf within `max_chi2_ndf`,
  sites ordered along the motion, hits in one window and on at least `min_wires` wires, no hit on two tracks; the
  number of tracks of each event is pinned (1, 3, 0, 2: the third event is a shower without seeds), so that a change
  that changes them is seen. The validation runs on the found tracks.
- `seed_finder` is unchanged by the move of its pipeline into `seeding::build_seeds()`: the seeds of the 412 test,
  and of 28 particle guns of 1000 events, 868 single interactions and 250 spills (337 501 seeds), are identical bit for
  bit before and after.
