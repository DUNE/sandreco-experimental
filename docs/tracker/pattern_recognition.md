# Tracker: pattern recognition

The pattern recognition of the tracker groups the hits of a spill into tracks: time windows, then seeds, then track
finding, before the final fit. This page describes each step; it starts with the time windows, the steps that follow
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
