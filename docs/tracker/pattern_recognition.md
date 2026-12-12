# Tracker: pattern recognition

The pattern recognition of the tracker groups the hits of a spill into tracks: time windows, then seeds, then track
finding, before the final fit. This page describes each step: the time windows, then the seeds; the steps that follow
will add their sections.

## Time windows

A spill lasts about 10 µs: the tracker sees the particles of the interactions in its targets and of interactions in the
rest of the detector (the ECAL, the magnet, the rock), at different times. Seed and track finding work on groups of
hits compatible in time: the time windows.

### Module

`sand::tracker::spill_slicer` (`src/processes/tracker/spill_slicer/`) reads the store of tracker hits, `tracker_hits`
(made by `sand::tracker::tracker_hit_builder`), and produces only the windows, as `sand::reco::timeranges`. The hits are
not copied, split or changed. It follows the pattern of the ECAL and GRAIN slicers (`sand::ecal::spill_slicer`,
`sand::grain::spill_slicer`). The configuration, requirements and products are in the Doxygen block of the module.

```json
{
  "sand::tracker::spill_slicer" : { "margin" : 10.0 },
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
window with fewer than `min_hits` hits (default 1) is dropped, and its hits are in no window. A hit whose interval is
not finite is an error (`UFW_ERROR`); the hit builder never makes one.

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
- `tracker_spill_slicer_config` (standalone, same folder): the configuration of the module; unknown keys, a
  configuration that is not an object, a missing `margin`, and invalid values of `margin` (negative, NaN, infinite,
  not a number) and `min_hits` (below 1, not an integer) are rejected.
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
{chi2, ndf}; an overload takes `sand::geoinfo::tracker_info` for the wires. For each hit the seed state is propagated
with the session, field only (`session::propagate_in_field()`, beta = 1), to the plane of its wire, and the TDC is
compared with the measurement model of the DAF:

    r = TDC - (t + L / v_w + |d| / v_d + t0_offset),    chi2 = sum r^2 / sigma_t^2,    ndf = hits - 6

with d the distance of closest approach of the propagated state to the wire, L the distance of that point from the
readout end, the calibration of the session, and sigma_t = `calibration.time_resolution`, the measurement variance of
the DAF. The distance is unsigned: no left-right choice is made; `kalman::wire_time()` takes a side, and the side used
is the sign of d, which gives exactly |d|. The state is taken as exact: its covariance is not used, and there is no
multiple scattering and no energy loss (field-only propagation). A seed with fewer than 7 hits (ndf < 1), a hit twice,
a key outside the store or a state that is not finite is refused with `std::invalid_argument` (`std::out_of_range` for
the key); a propagation that fails throws `std::runtime_error`.

**Rule for every seeder**: the `chi2` and `ndf` of a seed are those of `seed_quality()` on its state and hits; a
seeder may use any chi2 of its own to search, but never publishes it. Its module tests repeat the check of
`sand::test::tracker_seed_finder_check` (`tests/framework/412_modules`): ndf >= 1, ndf = hits - 6, and chi2 and ndf
equal, bit for bit, to `seed_quality()` recomputed with a session of the engine.

### Module

`sand::tracker::seed_finder` (`src/processes/tracker/seed_finder/`) reads the hits and the windows of
`sand::tracker::spill_slicer` and produces the seeds. The algorithm is in `seeding.hpp`, usable without the
framework; the propagations, the calibration and `seed_quality()` use a session of `sand::tracker::kalman::engine`.
Every setting is a configuration key; unknown keys and values out of range are rejected with `std::invalid_argument`.
The defaults and why:

| Key | Default | Justification |
|---|---|---|
| `points.max_chi2` | 9 | 99.73% quantile (3 sigma) of a chi2 with 1 dof (three views, two coordinates) |
| `points.min_crossing` | 0.05 | Geometric: below sin 5° = 0.087, the smallest angle of two views, above 0 (parallel views) |
| `triplets.max_gap` | 1 | Design choice: three stations, at most one skipped; values above 1 have not been studied |
| `triplets.max_slope` | 2 | Hand-chosen (63° from z in the bending plane), to be tuned with the seed validation |
| `triplets.max_line_chi2` | 9 | 99.73% quantile of a chi2 with 1 dof (a line through three points) |
| `bending_frame.min_sin` | 0.1 | Hand-chosen: a field closer than about 6° to z bends in xy, which the stations do not measure |
| `fit.max_iterations` | 10 | Hand-chosen, to be tuned with the seed validation |
| `fit.convergence` | 0.01 ns | Resolution scale: 1/350 of the 3.5 ns time resolution |
| `fit.prior_position` | 20 mm | Geometric: the wire pitch (a station point is known within a cell) |
| `fit.prior_slope` | 0.5 | Hand-chosen, wide against the slope errors of a triplet (0.03), to be tuned |
| `fit.prior_qop` | 0.01 /MeV | Hand-chosen (100 MeV), wide, to be tuned |
| `fit.start_offsets` | [0, -4, 4] mm | Measured (issue 189): seven starts gain at most 1.4 points within 5 ns |
| `fit.ambiguity_chi2` | 4 | chi2 difference of 2 sigma on one parameter (the time) |
| `min_wires` | 7 | 6 parameters + 1: ndf >= 1; also the least value accepted |
| `max_chi2_ndf` | 5 | 3 sigma quantile of chi2 / ndf at the typical ndf = 3 (4.7); measured (issue 189, see Validation) |
| `min_momentum` | 20 MeV | Hand-chosen, to be tuned with the seed validation |
| `window_tolerance` | 10 ns | The margin of the spill slicer (issue 188), about 3 sigma of the time resolution |
| `unique_points` | true | Hand-chosen (one seed per downstream station point), to be tuned with the seed validation |
| `covariance.sigma_position` | 5 mm | Measured (issue 189): above the widest core of the x residual (2.5 mm) |
| `covariance.sigma_slope` | 0.1 | Measured (issue 189): above the widest core of the tx residual (0.055) |
| `covariance.sigma_qop_relative` | 0.5 | Measured (issue 189): q/p pulls of core sigma 0.5 to 0.9 above 250 MeV |
| `covariance.sigma_qop_min` | 1e-4 /MeV | Hand-chosen: the q/p of 10 GeV, a floor for straight seeds |

The same justifications are in the code (`seeding::pipeline_settings`, `seed_pipeline.hpp`). The literals left in the code are mathematics
(the standard deviation of a uniform distribution, sqrt(12); midpoints; the three points of a triplet) and two
rounding tolerances: the collinearity test of the circle (relative 1e-12) and the angle under which two wires are
parallel, one view (1e-6 rad).

```json
{
  "sand::tracker::seed_finder" : {},
  "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges" },
  "prods" : { "seeds" : "tracker_seeds" }
}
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
   stations upstream, at most `triplets.max_gap` stations skipped (default 1, the design choice; values above 1 are
   accepted but have not been studied). The non-bending coordinate must follow a line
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
   (`unique_points`). The covariance is diagonal: `covariance.sigma_position` for x and y, `covariance.sigma_slope`
   for tx and ty, for q/p the fit variance scaled by chi2 / ndf when above 1 plus (`covariance.sigma_qop_relative`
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

**Choice of the defaults.** Three starts of the time fit (`fit.start_offsets` [0, -4, 4]): seven starts (0, ±3, ±6,
±9 mm) change the fraction within 5 ns by at most 1.4 points and the core sigma by at most 0.06 ns on 16 of the gun
samples, with more than twice the fits (measured with `max_chi2_ndf` 10). Covariance: `covariance.sigma_position` 5 mm
and `covariance.sigma_slope` 0.1 are above the widest cores measured in x (3.6 mm at `max_chi2_ndf` 10, 2.5 mm at 5,
e- 250 MeV) and tx (0.077 and 0.055): wide, as the track finding and the DAF need; y and ty are known 10 to 20 times
better than these widths say. `covariance.sigma_qop_relative` 0.5 gives q/p pulls of core sigma 0.5 to 0.9 above
250 MeV. `max_chi2_ndf` 5 is close to the 99.73% quantile of chi2 / ndf at the typical ndf = 3 (4.7). Without the
cut, the chi2 / ndf of `seed_quality()` has a long tail (spills: median 5.3, 45% above 10), and the matched seeds
within 5 ns of the true time fall from 92 - 98% at chi2 / ndf below 3 to 77 - 87% between 3 and 5 and 55 - 60%
between 8 and 10, while the time pulls stay within 3 for about 90% (the covariance is scaled by chi2 / ndf); above 50
most seeds of the single interactions are fakes. Against the earlier default 10, the cut at 5 costs 0 to 1.3 points
of primary efficiency in the guns, 0.7 in the spills and 2.1 in the single interactions, and gains 2 to 4.5 points of
seeds within 5 ns (core sigma 0.05 to 0.27 ns smaller), with 24 gun fakes instead of 69 and 15 fakes of the single
interactions instead of 24. The study material is outside the repository (issue 189).

### Tests

- `tracker_seed_finder` (standalone, `tests/standalone/seed_finder`): groups of adjacent wires; the point of two views
  and its stereo covariance (exact); the point of three views; ghosts of two particles removed by the third view, a
  missing third view flagged, and the ghost of three particles that no view removes; the bending frame of the field;
  circle, p_T and sign of q/p on constructed triplets (mirror, reversed field, dip, straight); the time of a constructed
  track from exact TDCs (exact to 1e-6 ns) and on smeared toys; the window cut; the order of the output for shuffled
  inputs.
- `tracker_seed_finder_config` (same folder): defaults, every key, unknown keys and invalid values
  (`std::invalid_argument`), `min_wires` 6 refused and 7 accepted.
- `seed_quality` (standalone, `tests/standalone/kalman_engine`): `kalman::seed_quality()` alone on a constructed track
  of nine wires: exact TDC give chi2 = 0 and ndf = 3; TDC shifted by known amounts give their chi2 (1, 4 + 9,
  (1 mm / v_d / sigma_t)^2, and 9 for the time of the seed late by sigma_t); TDC written from the unsigned distance
  fit wires on both sides of the track; the seed conversions; the errors (6 hits, a key outside the store, a hit
  twice, a state not finite, a bad direction, a failed propagation, an unbound session).
- `kalman_session` (`tests/standalone/kalman`): `session::propagate_in_field()` ignores the material of the session
  and accepts the massless hypothesis.
- `tracker_validation` (`tests/standalone/validation`): residuals, pulls, dp/p and charge of a seed.
- `412_tracker_seed_finder`, `413_tracker_seed_finder_rerun` and `412_tracker_seed_validation_output` (framework):
  digitization, hit builder, slicer and seed finder on the first three events of the test sample of the image; the
  seeds agree with an independent check (hits in their window, finite state, positive diagonal covariance, time in
  the window; ndf >= 1, ndf = hits - 6, chi2 and ndf equal bit for bit to `seed_quality()` recomputed with a session
  of the engine, chi2 / ndf within `max_chi2_ndf`), are written to ROOT; a second run of the chain and the seeds read back
  from the ROOT file are identical bit for bit; the validation of the seeds runs on them.
