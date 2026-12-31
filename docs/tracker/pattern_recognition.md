# Tracker: pattern recognition

The pattern recognition of the tracker groups the hits of a spill into tracks: spill slices, then seeds, then track
finding, then the track fit. This page describes each step.

## Spill slices

A spill lasts about 10 µs: the tracker sees the particles of the interactions in its targets and of interactions in the
rest of the detector (the ECAL, the magnet, the rock), at different times. Seed and track finding work on groups of
hits compatible in time: the slices of the spill. The studies on this page and the settings of the seeds
call a slice a *time window*.

### Module

`sand::tracker::spill_slicer` (`src/processes/tracker/spill_slicer/`) reads the store of tracker hits, `tracker_hits`
(made by `sand::tracker::hit_builder`), and produces the list of `sand::tracker::spill_slice`
(`include/tracker/spill_slice.h`): the interval of time of each slice and the keys of its hits. The store does not
change. The requirements and products are in the Doxygen block of the module
(`src/processes/tracker/spill_slicer/spill_slicer.cpp`), and so are its keys: every key is
required, and the Configuration section gives the type, unit, range, reference value and justification of each one
([Configuration of the chain](configuration.md)). The block of the framework test 510:

```json
{
  "sand::tracker::spill_slicer" : { "margin" : 10.0 },
  "reqs" : { "hits" : "tracker_hits_store" },
  "prods" : { "slices" : "tracker_slices" }
}
```

### Algorithm

Each hit carries the interval of the times at which its particle can have crossed the plane of the wire, given its TDC
(`sand::tracker::wire_hit::crossing_interval()`, issue 176): with the calibration of the wire (drift velocity v_d,
wire velocity v_w, offset t0), earliest = TDC - (max_radius / v_d + length / v_w + t0), latest = TDC - t0, best = the
midpoint. In the drift chambers of the samples below the interval is 224 to 240 ns wide, dominated by the maximum drift
time: the window of the hits of one interaction is about 470 ns wide (median), the spread of the crossing times plus the
width of the intervals.

1. The hits are sorted by the start (earliest) of their interval; equal starts by position in the store, so that the
   result does not depend on anything but the hits.
2. The first hit opens the first slice. Each following hit joins the slice if its interval overlaps it, or starts at
   most `margin` after its end (start - end <= margin); otherwise it opens the next slice. The end of a slice is the
   largest end of the intervals of its hits.
3. The interval of a slice is a `sand::reco::timerange`: `earliest` is the start of its first hit, `latest` the largest
   end of its hits, and `best` the middle, as in a hit.

The slices are ordered by time and disjoint (a slice starts more than `margin` after the end of the previous one), none
is empty, and every hit is in exactly one slice. Every hit has a finite crossing interval: the hit builder checks it as
it makes the hit, and the slicer relies on it.

### Choice of the margin

The recommended margin is **10 ns**. It comes from the study of issue 188, with the Monte Carlo truth of the tracker
digits (`sand::tracker::mc_truth`, issues 180 and 181) on the local integration of the tracker chain: digitization
(`drift_fast_digi`, seed 188), `hit_builder` (calibration with t0 = 0), the slicer, and a study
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

### Using the slices

A process of the next steps reads the hits of each slice from the slice, and never divides the store again:

```cpp
auto const& slices = get<sand::tracker::spill_slices>("slices");
for (auto const& slice : slices) {
  for (auto const& key : slice.hits) {
    auto const& hit = *key; // the hit, in the store of the context
  }
}
```

### Tests

- `tracker_spill_slices` (standalone, `tests/standalone/spill_slicer`): the algorithm, `make_spill_slices()`, on
  constructed hits: an empty store, a single hit, overlapping and touching intervals, a short hit inside a long slice, a
  gap just below, at and just above the margin, equal starts (order by position), the order of the store, every hit in
  exactly one slice.
- `tracker_spill_slicer_config` (standalone, `tests/standalone/spill_slicer`): the configuration of the module; valid values are accepted;
  a configuration that is not an object, a missing `margin`, an unknown key and invalid values of `margin` (negative,
  NaN, infinite, not a number) are rejected with `std::invalid_argument`.
- `510_tracker_spill_slicer` and `511_tracker_spill_slicer_rerun` (framework): digitization, `hit_builder`
  and the slicer on the first three events of the test sample of the image; each has one slice that contains all its
  hits, the slices agree with an independent check of the rules above, and a second run of the chain gives the same
  slices bit for bit.

## Seeds

In each slice, `sand::tracker::seed_finder` makes the starting points of the track finding: a state (x, y, tx, ty, q/p,
t) on a plane, with its covariance. The time matters as much as the rest: a quarter of the slices of a spill hold two
interactions, 288 ns apart (median), and the fit needs the time within a few ns to choose the sides of the wires (an
error of 10 ns gives 96% of right sides, 20 ns 76%).

A particle can have many seeds and seeds can share hits: choosing is the work of the track finder.

### The seed

`sand::tracker::seed` (`include/tracker/seed.h`) does not depend on the algorithm that made it:

- `state`: a `sand::tracker::state` ([State x and covariance C](../kalman/conventions.md#state-x-and-covariance-c)).
  The seed finder puts it at the most downstream point, with motion downstream. The covariance is full, not diagonal.
- `slice`: the index of its slice; `hits`: the keys of its hits, sorted, each once.
- `chi2`, `ndf`: the state against the TDC of its hits, with the time resolution of the calibration. For each wire the
  expected TDC is t + L / v_w + |d| / v_d + t0, with d the distance of the track from the wire and L the distance along
  the wire to its readout. The distance has no sign, so there is no choice of sides. ndf is the number of hits minus 6,
  at least 1: a seed has at least 7 hits.

### Method

The code is in `src/processes/tracker/seed_finder/`, one file for each step. The keys, with their reference values and
the reasons for them, are in the Doxygen block of `seed_finder.cpp`.

1. **Points** (`space_points.hpp`). In each view of a station, the hits on adjacent wires whose crossing intervals
   overlap make a group. Its coordinate is the mean of its wires, with the error of a uniform distribution over their
   cells. Three groups of the three views make a point if their times overlap and they cross within `max_point_chi2`.
   The groups that are in no such point are tried in pairs, because a view can miss the signal of a particle. The wires
   are at 0 and ±5°, so x is known about 16 times worse than y.
2. **Triplets** (`point_triplets.hpp`). Each point is tried as the most downstream of three points in different
   stations. The other two are searched upstream, each in the nearest station that has a good one, with at most
   `max_gap` stations skipped in all. The times of the three points must overlap. Along the field the track does not
   bend, and the points must be on a straight line within `max_line_chi2`; across the field it bends, and only the slope
   between two points is limited, by `max_slope`. The straight line through the points is the start of the next step.
3. **Time and momentum** (`time_fit.hpp`). The earliest hit of each group is used, so 6 to 9 hits, and 6 are too few.
   The particle passed on one side of each wire, and the sides are unknown. With the sides chosen, the expected TDCs are
   almost linear in the state, and a linear least squares gives the correction to the start, with all the six
   parameters. All the choices of sides are tried, 512 with nine wires; the best chi2 wins and is solved a second time
   from its own solution. The start has q/p = 0 with the error `prior_qop`. The propagation is that of the Kalman fit
   for a pion, with field and material.
4. **Selection.** A seed needs a momentum of at least `min_momentum`, chi2 / ndf within `max_chi2_ndf`, and a time in
   its slice within `time_tolerance`. The seeds are ordered by slice, then by chi2 / ndf.

**Ambiguous solutions.** The wires of a view are aligned from station to station. For a track almost along z, a shift
across the wires and a change of the time can compensate each other, and two choices of sides can agree with the TDCs
almost equally well. Such a seed says so in its errors: among the solutions within `ambiguity_chi2` of the best one, the
one with the most different time is taken, and its difference d from the best one widens the covariance by d d^T. A
solution with a time outside the slice by more than `time_tolerance` cannot be the particle and is ignored.

### Performance

Release build, reference configuration, geometry `nd_hall_with_lar_tms_sand_drift1_v2026.03.06`, field 0.6 T along x;
250 full spills and 868 single interactions. The particles are the primary muons, pions and protons with a polar angle
below 63° and at least 7 digits in at least 3 stations. A seed is right if it has at least 7 hits of the particle and
its time is within 5 ns of the true one. The errors are binomial.

| | first seed finder | requirement | goal | this one |
|---|---|---|---|---|
| particles with a right seed, spills | 95.6% | 95.6% | 98% | 97.6 ± 0.6% (538 / 551) |
| particles with a right seed, single interactions | 73.4% | 73.4% | 85% | 81.0 ± 1.3% (774 / 955) |
| the same, particles with 3 stations, both samples | 2% (1 / 46) | 50% | 80% | 6.5 ± 3.6% (3 / 46) |
| right seeds among all, spills | 91% | 80% | 90% | 91.2 ± 0.2% (22178 / 24317) |
| particles with a track, spills | 96.6% | 96.6% | 98% | 98.0 ± 0.6% (540 / 551) |
| particles with a track, single interactions | 78.3% | 78.3% | 85% | 82.0 ± 1.2% (783 / 955) |
| CPU time of the seeds per spill | 42 ms | 85 ms | 42 ms | 60 ms |

The first seed finder was measured with the two passes that the track finder had then. In the single interactions 88.7%
of the seeds are right (20464 / 23071). There are 97 seeds per spill and 27 per single interaction.

**Errors on the time.** The median is 2.0 ns; 2.6% of the seeds have more than 20 ns and 0.2% (96 of 47,388) more than
200 ns, the largest 1.1 µs, in a long slice. These are the ambiguous seeds.

### Known limits

- **Particles in 3 stations only.** 3 of 46 have a right seed, against 50% required and 80% as the goal; accepted for
  now, with an issue of its own to come. A seed needs a point in three stations, so these particles have no spare one.
  Of the 43 without a right seed, 29 do not have a point in each of the three stations, 4 have the points but no
  triplet, 2 have no solution of the time fit, 4 fail the cut on chi2, and 4 have a seed that is not right. The main
  reason is the crowding: with only the hits of the particle itself, 25 of the 43 get a seed, because the hits of nearby
  particles no longer join its groups and move its points. The other 18 fail even alone, 14 of them for lack of three
  points. So at most 28 of the 46 (61%) are within reach of this method with these settings: the goal is not.
- **Single interactions** are below the goals, 81% against 85% for the seeds and 82% against 85% for the tracks. Of the
  181 particles without a right seed, 74 do not have a point in three stations, 46 fail the cut on chi2, 32 have points
  that make no triplet, 18 have a seed that is not right and 11 have no solution of the time fit.
- **CPU time**: within the requirement, above the goal of the 42 ms of the first seed finder. The median is 36 ms, and
  the slowest spill takes 1.8 s: it has a slice of 1343 hits, which make 6334 triplets.
- **Steep tracks.** With a slope of 1 across the field some seeds are lost, and at the limit `max_slope`, 2, there are
  none.
- **Wrong time.** When two solutions are almost equal the wrong one can win: 7% of the seeds of the spills and 8% of the
  single interactions are more than 5 ns off. The errors of the ambiguous ones are wide.
- **Seeds of two particles.** Points of different tracks can make a good triplet: 0.1% of the seeds of the spills and
  1.8% of those of the single interactions have fewer than 7 hits of one particle, more than with the first seed finder
  (0.03% and 0.6%).
- Backward particles have no seed: the motion is downstream.

### Tests

- `seed_finder_space_points`, `seed_finder_point_triplets`, `seed_finder_time_fit` (standalone,
  `tests/standalone/seed_finder`): each step on hits calculated from known tracks.
- `seed_finder_config` (same folder): the keys of the configuration.
- `512_tracker_seed_finder`, `513_tracker_seed_finder_rerun` and `512_tracker_seed_validation_output` (framework): the
  chain up to the seeds on three events of the test sample. The chi2 of every seed is calculated again from its state
  and hits; a second run gives the same seeds bit for bit.

## Track finding

From the seeds of each slice, the track finder collects all the hits of each track, upstream and downstream of its seed.
To choose them it fits them with the DAF of the Kalman engine, but it does not write these fits: its output is a list of
candidates, which the [track fit](#track-fit) turns into tracks. The finder has a common part and an algorithm-specific
step behind a narrow interface: this section describes the first algorithm, a road around the seed and the DAF; the
combinatorial Kalman filter (step 18b) will plug into the same `algorithm` key.

### Module

`sand::tracker::track_finder` (`src/processes/tracker/track_finder/`) reads the hits, the slices of
`sand::tracker::spill_slicer` and the seeds of `sand::tracker::seed_finder`, and produces the candidates. The common
part is in `finding.hpp`, the step "road_daf" in `road_daf.hpp`, both files of the module (rule 1 of
[architecture.md](architecture.md): code used by one module only is in its folder) and usable without the framework; the
propagations and the fits use the field, the material and the step of `sand::tracker::tracker_kalman`, the constants of
the wires and the settings of `sand::tracker::kalman::engine` from their globals: the finder has no copy of them.

```json
{
  "sand::tracker::track_finder" : {
    "algorithm" : "road_daf", "direction" : "along", "road_sigmas" : 3.0, "road_time_tolerance" : 10.0,
    "max_missing_stations" : 2, "road_passes" : 2, "road_first_stations" : 6, "used_weight" : 0.5, "min_wires" : 7,
    "max_chi2_ndf" : 5.0, "max_used_fraction" : 0.2, "allow_shared_hits" : false
  },
  "reqs" : { "hits" : "tracker_hits_store", "slices" : "tracker_slices", "seeds" : "tracker_seeds" },
  "prods" : { "candidates" : "tracker_candidates" }
}
```

Every key is required; a missing key, a wrong type or a value out of range stops the job at configuration with
`std::invalid_argument`. The keys, with their type, unit, range, reference value and justification, are in the
Configuration section of the Doxygen block of the module
(`src/processes/tracker/track_finder/track_finder.cpp`); the measurements behind
the values are in "Validation" and "Choice of the reference values" below.

The only numeric literals of the finder that are not keys are the fit hypothesis, the pion (211,
`track_finder::s_fit_hypothesis`: not a key, because choosing the hypothesis of a track is the particle
identification, a later step).

The product, `candidates`, has one `sand::tracker::track_candidate` (`include/tracker/track_candidate.h`) for each
accepted track: its hits, without the sides of the wires, the index of its slice, the state of the last fit on the last
plane along the motion, and the particle used to follow the track (the pion).

### Common part

`sand::tracker::finding::find_tracks()`, slice by slice (called window here), on the hits of the slice:

1. **Order.** The seeds of the window are tried by their chi2 / ndf, increasing; then ndf, decreasing (more hits for the
   same quality); then by the keys of their hits and their position in the collection, so that the order does not depend
   on the seeder's output order of equal seeds (`order_seeds()`). A seed with ndf < 1 or a chi2 that is not a number
   goes last.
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

**Output.** One `sand::tracker::track_candidate` per accepted candidate, in the order of the windows and of acceptance.
It has no field of the finder: the seed of a track is not stored. The module logs, per event, the counters of the
job: seeds tried, skipped for their used hits, without a candidate, fits failed, too few wires and above the chi2 cut.

**Interface of the algorithm step** (`finding::algorithm_step`, a `std::function`, no class hierarchy): in, one seed,
the hits of its window with the flag of the free ones, and the `fit_setup`; out, a candidate (a Kalman track with its
sites, the DAF outcome, the prior and the direction of the fit) or nothing. Everything else (order, used hits,
acceptance, output) is common.

### Algorithm: road and DAF

`sand::tracker::finding::road_daf()`:

1. **Road.** From the seed state with its covariance (`seed.state`), the state is propagated plane
   by plane, downstream and upstream (field, material, pion), only to the planes that have free
   hits (`build_road()`). Each hit of the plane passes two gates and then gives its two side candidates to the site of
   the plane:
   - distance: |c| <= rho r_max + `road_sigmas` sqrt(H C H^T), with c the signed distance of the predicted crossing
     from the wire in the wire plane and H its derivative (`kalman::expected_distance()`, the coordinate the wire
     measures), C the covariance of the predicted state, r_max the maximum drift radius and rho = sqrt(1 + t_n^2),
     t_n the slope of the track across the wire (a drift radius r is the distance rho r in the wire plane);
   - time: the crossing-time interval of the hit (`wire_hit::crossing_interval()`, earliest to latest) within `road_time_tolerance` of the
     predicted time.

   A direction stops when a propagation fails, after more than `max_missing_stations` consecutive stations without a
   gated hit, at the end of the tracker, or, for the first road, after `road_first_stations` stations (the seed
   station included).
2. **DAF.** The sites of the road, ordered along the motion (or against it, `direction`), are fitted by the DAF of the
   engine (`kalman::daf_fit()`), with the seed as prior moved with its covariance to the first site of the fit order:
   far from the first site, the covariance that the final pass of the DAF inflates (`final_prior_scale`) would be
   transported over that distance in every pass, and the smoother loses positive definiteness there.
3. **Next roads.** With `road_passes` 2 the road is made again from the smoothed states of the fit (each
   becomes the current state when the walk reaches it, with the narrow covariance of the fit), over the whole tracker,
   and fitted again with, as prior, the smoothed state of the previous fit closest to the new first site. A road with
   the same hits as the previous one ends the passes (the fit would be the same); a failed fit ends them, keeping the
   last successful fit.

The wire lookup and `kalman::expected_tdc()` are those of the bridge and of the core:
there is no second measurement model.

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
(380 reconstructable primaries) and 300 π+ of 1 GeV, seed covariance 1 mm and 0.02, up to 10 passes over the seeds:

| road and prior | interactions: primary eff. | clone rate | π+ 1 GeV: primary eff. | clone rate |
|---|---|---|---|---|
| whole tracker from the seed, one pass | 59.2% | 34.0% | 93.9% | 31.2% |
| whole tracker, then from the fit with the fit as prior | 60.3% | 32.3% | 94.6% | 30.5% |
| first road 4 stations, then the whole tracker, seed as prior | 73.9% | 37.5% | 96.3% | 25.4% |
| the same, and the fit as prior of the second fit (the code) | 74.2% | 36.5% | 96.3% | 24.3% |
| first road 8 stations, then the whole tracker, seed as prior | 71.8% | 28.0% | 95.6% | 20.1% |

The scan of `road_first_stations` with the final code is in "Choice of the reference values".

### Validation

**The numbers of this section and of "Choice of the reference values" are older than the present seed finder.** They
were measured with the first one (triplets of stations with a circle, a diagonal covariance) and with a second pass,
which built new seeds on the free hits. Issue 213 replaced the first and removed the second. The efficiency with the
present code is in "Seeds", "Performance": 98.0% of the particles in the spills and 82.0% in the single interactions,
with another definition of the particles than here. The other measurements were not repeated. The resolutions and the
pulls are those of the fit of the finder, which wrote the tracks until issue 215; those of the present fit are in "Track
fit", "Performance". The comparisons are with the module `ideal_tracks`, removed by the same issue.

Measured with `sand::tracker::track_validation` (`docs/tracker/validation.md`: association, reconstructable
particles, clones, fakes, fit quality) on the local integration of the tracker chain (issues 181, 188, 189 and 190):
digitization (`drift_fast_digi`, seed 189), `hit_builder`, the slicer (margin 10 ns), the seed finder and the
track finder. Geometry `nd_hall_with_lar_tms_sand_drift1_v2026.03.06`, uniform field 0.6 T along x. Samples: 28
particle guns of 1000 events (e±, µ±, π± and protons from 100 MeV to 4 GeV), 868 single interactions (1124
reconstructable primaries) and 250 spills (565 reconstructable primaries). The resolutions are compared with
`ideal_tracks` (issue 181: the DAF on the true hits of each particle, with its true hypothesis) on the same
events.

Every number of this section is measured with the reference values of the modules: the seed covariance per
coordinate, `road_first_stations` 6 and `max_used_fraction` 0.2. The exceptions are the scans of "Choice of the
reference values", which compare configurations.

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

**Efficiency in busy events** (forward primaries: polar angle at production below 63°, the `max_slope` of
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

**Time.** Release build, one core of an otherwise idle machine, with the present seeds: the track finder takes 41 ms per
spill and 19 ms per single interaction.

### Choice of the reference values

The reference values of the modules (their Doxygen blocks) were chosen on scans of configurations.
Three configurations appear: **A**, the earlier defaults (seed covariance 5 mm for x and y and 0.1 for tx and ty,
`road_first_stations` 4, `max_used_fraction` 0.5); **B**, A with the seed covariance 1 mm and 0.02, closer to the true
errors of the seeds (see "Why the first road is short"); **PC**, A with the seed covariance per coordinate (2 mm, 0.2
mm, 0.03, 0.01), now the reference. The numbers of the reference values are those of "Validation".

**Scans** (configuration B, one key changed; single interactions: primary efficiency, clone rate, fake rate; spills:
primary efficiency, clone rate):

| configuration | interactions: efficiency | clones | fakes | spills: efficiency | clones |
|---|---|---|---|---|---|
| B (A otherwise) | 75.8% | 35.3% | 0.4% | 95.6% | 28.6% |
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

- `road_passes`: the second road, from the fit, is what finds the tracks (0 stations: a whole-tracker road from the
  seed); a third pass changes 1 primary. Kept at 2.
- `road_first_stations`: the efficiency is highest at 4 (2 and 3 stations do not measure q/p well enough, 8
  and 10 lose the particles that scatter or curl in the first stations); a longer first road gives fewer clones, which
  are mostly the interleaved splits of one particle described above. On the guns, 5 and 6 stations keep the efficiency
  and lower the clones (π+ 1 GeV 25.2% at 4, 21.5% at 5, 20.6% at 6; µ- 1.5 GeV 15.9%, 12.4%, 13.8%). With B, 6
  trades 0.3 points of efficiency in the single interactions (4 primaries of 1124, 2 of 565 in the spills) for 6
  points fewer clones; with the per-coordinate seed covariance it loses no primary of the single interactions (the
  cuts of the acceptance, below): 6 is the reference value.
- `road_sigmas` 2 and `max_missing_stations` 3 change the efficiency by less than 0.3 points. Kept.
- `allow_shared_hits`: on the single interactions the shared hits give more tracks (2245 against 2149), more clones
  and fakes, and 0.5 points less efficiency (the first track takes the hits, the later candidates of the same particle
  pass the cuts with them). Kept false.
- Seed covariance 1 mm and 0.02 (B) against A: +2.0 points of efficiency in the single interactions, +0.2 to +1.1
  for pions, fewer µ clones (µ- 1.5 GeV 15.9% against 22.8%), the same in the spills. The seed pulls (below) do not
  support 1 mm and 0.02 either: the reference is one value per coordinate.

**Seed covariance.** The pulls of the seeds (seed finder alone, its validation of issue 189, 28 guns, single
interactions and spills; core sigma of a Gaussian fit, ranges over the samples) show whether a covariance matches the
errors of the seeds: a width of 1 means the prior neither over- nor under-weights the seed. The errors are not the same
in x and y: the wires measure y (the views at 0 and ±5° stereo), so x is known to about sigma_y / sin(5°). The core
residuals of the seeds are 1.6 - 2.5 mm in x (single interactions 2.07), 0.16 - 0.26 mm in y (0.20), 0.024 - 0.055 in
tx (0.037), 0.0076 - 0.016 in ty (0.011).

| covariance (x, y, tx, ty) | pull x | pull y | pull tx | pull ty |
|---|---|---|---|---|
| A, earlier defaults: 5 mm, 5 mm, 0.1, 0.1 | 0.32 - 0.41 | 0.03 - 0.04 | 0.24 - 0.37 | 0.08 - 0.11 |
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
of 1124), both better than A. PC was the reference: the keys `covariance.sigma_x` 2 mm, `sigma_y` 0.2 mm, `sigma_tx`
0.03 and `sigma_ty` 0.01 of the first seed finder replaced `sigma_position` and `sigma_slope`, the values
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
  fall (0: -0.4 points). The reference value is 0.2.
- `road_first_stations` 6 against 4: with the earlier default covariance (A) it costs 1.4 points of efficiency in the
  single interactions (16 primaries), with PC none (849 primaries in both) and one primary of 565 in the spills; the
  clones fall by 6.6 points (single interactions) and 2.5 (spills). Likely, not checked: the longer first road needs
  the narrower prior in y and ty of PC. The reference value is 6, with PC.
- Together (PC, `road_first_stations` 6, `max_used_fraction` 0.2, the reference values) against A: +1.6 points of efficiency in
  the single interactions (847 against 830 primaries), one primary fewer in the spills (539 against 540), clones from
  35.1% to 24.6% (single interactions) and from 29.1% to 22.6% (spills), fakes from 0.2% to 0.1%, µ- clones from 22.8%
  to 9.6%. The clones stay above 10% except for the muons: what remains is described in "Clones" (Validation), which
  these cuts do not address.

### Limits

- **Clones are a known limit of this version.** With the reference values the clone rate is 24.6% of the tracks in the single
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
- Seeds and hence tracks need a particle moving downstream with a slope below `max_slope` (2, 63°) and at
  least three stations; backward and large-angle particles are not found (see the seeds).

### Tests

- `tracker_finding` (standalone, `tests/standalone/finding`, `finding.hpp` and `road_daf.hpp` without the framework: it
  links the library of the module and includes the two headers from the folder of the module): the checks of
  `finder_config` and `road_config` (every range edge, the settings not set, the messages); the distance gate just
  inside and just outside (exact, with `std::nextafter`; the time gate, in the unnamed namespace of `road_daf.cpp`, is
  reached through the road), and the gates on a track (a late hit and a wire two cells away excluded); the road stops at
  the end of the tracker, after more than `max_missing_stations` consecutive stations (and not before), at the station
  limit of the first road, and when the propagation fails; the road and the DAF fit a track along and against the
  motion, with one and two passes; a long track (52 stations) with a seed of q/p a quarter of the true one, known to
  100%, is fitted from a short first road with every hit assigned and the q/p within 3 sigma, the second fit starting
  from the first; the order of the seeds (chi2 / ndf, ndf, keys, position, NaN and ndf < 1 last); the bookkeeping of
  used hits (sum of the side weights); the acceptance (fit failed, too few wires, chi2 cut); two tracks and a second
  seed of the first, which is skipped; shared hits.
- `track_finder_config` (standalone, `tests/standalone/track_finder`): a missing key, a value of the wrong
  type, invalid values, `min_wires` 6 refused and 7 accepted, `road_first_stations`
  above 0 with `road_passes` 1 refused.
- `514_tracker_track_finder` (framework): digitization, hit builder, slicer, seed finder and track finder on four
  events of the test sample of the image, checked by an independent module (`tests/framework/514_modules`): the hits of
  each candidate sorted and each once, in its slice and on at least `min_wires` wires, no hit on two candidates, the
  state on the last plane of the hits, and the pion; the number of candidates of each event is pinned (2, 3, 0, 2: the
  third event is a shower without seeds), so that a change that changes them is seen. The track fit and the validation
  run on the candidates.

## Track fit

`sand::tracker::track_fitter` (`src/processes/tracker/track_fitter/`) turns each candidate into a track: it decides on
which side of each wire the track passed, how much each hit belongs to it, and fits it as a muon, as a pion and as a
proton. It does not choose the particle, and adds no hit.

```json
{
  "sand::tracker::track_fitter" : { "temperatures" : [81.0, 81.0, 9.0, 4.0, 1.0, 1.0], "chi2_cut" : 9.0,
    "max_iterations" : 10, "convergence_threshold" : 0.001, "prior_scale" : 10000.0 },
  "reqs" : { "hits" : "tracker_hits_store", "candidates" : "tracker_candidates" },
  "prods" : { "tracks" : "tracker_tracks" }
}
```

The keys, with their reference values and the reasons for them, are in the Doxygen block of `track_fitter.cpp`.

### The track

`sand::tracker::track` (`include/tracker/track.h`):

- `slice`: the index of its slice; `hits`: along the motion, each once, with its `side` and its `weight`. The weight is
  between 0 and 1: how much the hit belongs to the track. A hit of weight 0 stays in the list;
- `fits`: always three, muon, pion and proton, with the state on every plane along the motion, chi2 and ndf. A fit that
  failed has no states and says why in `failure`. At least one succeeded.

The three fits share the hits, the sides and the weights. ndf is the sum of the weights minus 6.

### Method

All the fits go from the last plane upstream: a particle that stops loses most of its energy at the end, and in this
direction the energy grows and the fit cannot stop in the material
([Fit direction](../kalman/daf.md#fit-direction)). One fit (`filter_and_smooth.hpp`) is one Kalman filter through the
planes and one smoother back, with the weights as they are.

1. **Annealing** (`annealing.hpp`), with the particle of the candidate. The two sides of a wire, and the hits of one
   plane, compete. At the start all have the same weight. After each fit the weight of each one is computed again from
   its chi2 to the track, at a temperature that goes down (`temperatures`): at a high temperature the weights are
   similar and the errors of the TDCs large, so a wrong start can be corrected; at 1 they are those of the measurement.
   A hit far from the track, beyond `chi2_cut`, loses its weight. The last temperature is repeated until the weights
   change by less than `convergence_threshold`. The method is that of the
   [deterministic annealing filter](../kalman/daf.md) used by the track finder.
2. **Three fits**, with these weights fixed. All start from the track of the annealing, with its covariance multiplied
   by `prior_scale`, so that the hits do not count twice. The equations of all three are linear around that same
   track.

A candidate is discarded if the annealing fails, or if all the three fits fail. The log counts both; the reasons are in
the debug messages.

### Performance

The samples and the particles are those of "Seeds", "Performance": spills / single interactions, 551 / 955 particles.
The state is compared with the true one on the first plane. The errors are binomial, and from a bootstrap of the events
for the rest. The old fit is that of issue 180 on the true hits, against the motion, and that of the track finder in the
chain. A candidate discarded by the track fitter, or a particle without a candidate on the true hits, counts as a failed
fit.

**True hits** ([ideal candidates](validation.md#ideal-candidates)), each particle fitted with its own mass:

| | requirement | goal | old fit | track_fitter |
|---|---|---|---|---|
| fits that succeed [%] | 97.5 / 98.5 | 99 / 99.5 | 97.6 ± 0.6 / 98.7 ± 0.4 | 97.8 ± 0.6 / 98.6 ± 0.4 |
| hits on the right side [%] | 98.5 / 97 | 99.5 / 98.5 | 98.96 ± 0.06 / 97.41 ± 0.32 | 98.95 ± 0.06 / 97.37 ± 0.32 |
| dp/p, half width [%] | 4 / 7.5 | 3.5 / 7 | 3.86 ± 0.20 / 7.08 ± 0.41 | 3.88 ± 0.19 / 7.05 ± 0.40 |
| dp/p, median [%] | within 1 | within 0.5 | 0.22 ± 0.24 / -0.74 ± 0.30 | 0.21 ± 0.24 / -0.72 ± 0.30 |
| pulls, half width, least to most of six | 0.9 to 1.3 | 0.9 to 1.1 | 0.92 to 1.08 / 0.96 to 1.18 | 0.93 to 1.08 / 0.97 to 1.18 |
| pulls, median furthest from 0 (time) | within 0.5 | within 0.2 | 0.49 ± 0.06 / 0.22 ± 0.03 | 0.49 ± 0.06 / 0.22 ± 0.03 |

**Chain**, every candidate of the track finder that belongs to one of the particles, fitted as a pion:

| | requirement | goal | old fit | track_fitter |
|---|---|---|---|---|
| fits that succeed [%] | 99 | | 100 / 100 | 99.8 ± 0.2 / 99.6 ± 0.2 |
| hits on the right side [%] | 98.5 / 98 | | 99.03 ± 0.04 / 98.48 ± 0.10 | 98.99 ± 0.06 / 98.50 ± 0.09 |
| dp/p, half width [%] | 4.5 / 9.5 | | 4.20 ± 0.22 / 8.85 ± 0.65 | 4.23 ± 0.22 / 8.80 ± 0.64 |
| CPU time per spill [ms] | 40 | 20 | 34.0 ± 1.8 | 15.4 ± 0.8 |

The CPU time is that of a release build on one core. For the old fit it is that of all the fits inside the track finder,
which still makes them to choose the hits: the finder takes 34.2 ± 1.8 ms and the fitter comes on top. The old fit has
no failure in the chain by construction: the finder dropped a candidate whose fit failed.

### Known limits

- **The failures are candidates of low momentum.** On the true hits 19 of the 1506 particles lose their candidate in the
  annealing, all because a propagation fails; their momentum is between 165 and 906 MeV/c. Below 500 MeV/c success is
  87% in the spills; above 1 GeV/c it is 100%.
- **The errors of the slow protons of the chain are too small.** The annealing follows the pion of the finder, and the
  fit as a proton is linear around that track. For the protons of 100 and 200 MeV of the particle guns the pull of q/p
  is 3.9 and 2.4 wide, and 1.1 at 500 and 750 MeV.
- **In the interactions the errors of the chain are too small**: the pulls are 1.3 to 1.5 wide, as with the old fit.
- **Electrons** are fitted without the energy that they radiate (issue 174).

### Tests

- `track_fitter_filter_and_smooth`, `track_fitter_annealing`, `track_fitter_slow_proton` (standalone,
  `tests/standalone/track_fitter`), on simulated signals in the real geometry: exact signals give back the true state
  and the right sides; the pulls of many tracks have median 0 and half width 1 within 0.3; a hit far away loses its
  weight, and two hits of a plane compete; a propagation that fails gives a reason and no states; the momentum of a slow
  proton at the first plane.
- `track_fitter_config` (standalone): missing, unknown and wrong keys.
- `506_tracker_track_fitter` (framework): the fit of the [ideal candidates](validation.md#ideal-candidates) of four
  events. Each track has the hits of its candidate, in order, and three fits with a state on each plane.
