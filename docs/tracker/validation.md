# Tracker: validation against the Monte Carlo truth

The module `sand::tracker::tracker_validation` (`src/processes/tracker/validation/`) compares a collection of tracks
with the Monte Carlo truth of the event: which true particle each track belongs to, how many true particles are found,
how many tracks are clones or fakes, and how well the fit measures the state at the start of the track. It works on the
tracks of any step of the tracker chain, chosen in the configuration: the tracks built from the truth by
`tracker_ideal_tracks` today, those of the track finder and of the final fit later. This page defines every number it
gives. The requirements and output names are in the Doxygen block of the module.

It is a validation module: it reads the truth library `sand_tracker_mc_truth`, which no reconstruction component may use
(the ctest `mc_truth_boundary`; allow-list in `tests/code_rules/check_mc_truth_boundary.py`). The functions that
implement the definitions are in `validation_metrics.hpp` of the module, checked by the standalone test
`tracker_validation`.

## Running it

After the digitization, `tracker_hit_builder` and the step that makes the tracks:

```json
{
  "sand::tracker::tracker_validation" : {
    "min_purity" : 0.5,
    "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
    "electrons" : { "photon_threshold" : 10.0 },
    "genie" : false,
    "label" : "gun_mu+_1000MeV",
    "output" : { "root" : "gun_mu+_1000MeV.root", "summary" : "gun_mu+_1000MeV.json" },
    "binning" : { "momentum" : [40, 0.0, 4000.0], "theta" : [36, 0.0, 3.141592653589793],
                  "dp_over_p" : [200, -0.5, 0.5], "pull" : [100, -10.0, 10.0], "chi2_ndf" : [100, 0.0, 10.0],
                  "purity" : [20, 0.0, 1.0001], "radiated_fraction" : [10, 0.0, 1.0] }
  },
  "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "tracks" : "ideal_tracks" },
  "prods" : {}
}
```

Every key is required; a missing key, a wrong type or a value out of range stops the job at configuration with
`std::invalid_argument` ([Configuration of the chain](configuration.md)). The values, units and justifications are in
the reference configuration `config/tracker/tracker_validation.json`; a job changes the label and the output files:

<!-- reference table: tracker_validation -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `min_purity` | 0.5 | - | The particle owns the majority of the hits of the track: the usual definition of a match (issue 181, docs/tracker/validation.md). |
| `reconstructable.min_hits` | 10 | digits | Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the studies of issues 188, 189 and 190. |
| `reconstructable.min_stations_with_digits` | 2 | stations | Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the studies of issues 188, 189 and 190. |
| `electrons.photon_threshold` | 10.0 | MeV | The gamma threshold of edep-sim: photons are recorded only above about 10 MeV, so the radiated fraction is complete above it (docs/tracker/validation.md). |
| `genie` | false | - | Without GENIE the vertex is the first point of the primary ancestor, which every sample has; the particle guns have no GENIE record. A job on neutrino interactions with their GENIE record may set true. |
| `label` | "" | - | A name of the sample in the summary; each job sets its own. |
| `output.root` | "tracker_validation.root" | - | A file name; each job sets its own. |
| `output.summary` | "tracker_validation.json" | - | A file name; each job sets its own. |
| `binning.momentum` | [40, 0.0, 4000.0] | MeV | Presentation only, no selection depends on it: 40 bins of 100 MeV up to 4 GeV, the highest momentum of the particle guns. |
| `binning.theta` | [36, 0.0, 3.141592653589793] | rad | Presentation only, no selection depends on it: 36 bins of 5 deg over [0, pi]. |
| `binning.dp_over_p` | [200, -0.5, 0.5] | - | Presentation only, no selection depends on it: 200 bins of 0.005 over [-0.5, 0.5]. |
| `binning.pull` | [100, -10.0, 10.0] | - | Presentation only, no selection depends on it: 100 bins of 0.2 over [-10, 10]. |
| `binning.chi2_ndf` | [100, 0.0, 10.0] | - | Presentation only, no selection depends on it: 100 bins of 0.1 over [0, 10]. |
| `binning.purity` | [20, 0.0, 1.0001] | - | Presentation only, no selection depends on it: 20 bins of 0.05; the upper edge is above 1, so that a purity of 1 is in the last bin. |
| `binning.radiated_fraction` | [10, 0.0, 1.0] | - | Presentation only, no selection depends on it: 10 bins of 0.1; also the bins of the electron summary. |
<!-- end of reference table -->

The module writes a ROOT file with histograms and two ntuples, and a JSON summary of the main numbers of the job (one
sample). Both are written at the end of the job. The script `validation_summary.py`, next to the module, compares two
summaries (`compare a.json b.json`: every number that differs) or prints a Markdown table of a group of fits over
several summaries (`table --group primary/along *.json`). The framework test `409_tracker_validation` runs the module
after `tracker_ideal_tracks` on the test sample of the image, and `409_tracker_validation_output` checks the two files.

## Truth of the digits

From `sand::tracker::mc_truth::make_event_truth()` (the
[README](../../src/data/tracker/mc_truth/README.md) of the library): each digit has an **owner**, the particle that set
its TDC (the particle of its earliest signal). A digit with signals of other particles is **shared**: it still belongs
to its owner only. The true particles are the charged particles of the particle table that own at least one digit.

## Association

The **hits** of a track are its distinct digits: a digit enters a site twice, once per side, and counts once.

- Each track is associated with the particle that owns the largest number of its hits. A shared digit counts for its
  owner only; a digit without an owner counts in the hits only. Among particles with the same count, the lowest track
  id is taken.
- **Hit purity**: the number of hits owned by that particle over the hits of the track.
- **Matched**: purity at least `min_purity` (0.5 in the reference).
- **Primary match** of a particle: among the matched tracks of that particle, the one with the highest purity, then
  the most owned hits, then the first in the collection.
- **Clone**: a matched track that is not the primary match of its particle.
- **Fake**: a track that is not matched; no particle reaches the threshold.

## Reconstructable particles and efficiency

A true particle is **reconstructable** if it is charged and owns at least `reconstructable.min_hits` digits (10 in the
reference) in at least `reconstructable.min_stations_with_digits` **stations with digits** (2 in the reference). The
stations with digits of a particle are the tracker stations where it owns at least one digit (the parent station of the
wire of the digit, by index in `sand::geoinfo::tracker_info::stations()`), not every station it crosses: a station
crossed without an owned digit does not count.

The **efficiency** is the fraction of the reconstructable particles that have a primary match. It is given in total,
per species (`mu+`, `pi-`, `proton`, ...: the names of the particle table), for the primary particles of edep-sim (no
parent trajectory) and the secondaries, and versus the momentum and the polar angle at production (the initial
momentum of the trajectory; the polar angle from +z).

## Rates per track

Over all the tracks of the collection: the **clone rate** and the **fake rate** (clones or fakes over all tracks) and
the mean hit purity; in total and by the species of the associated particle (`none` if no hit has an owner). Versus
momentum, the true momentum of the associated particle at the start of the track.

## Start of the track

The **start of the track** is its first site along the motion, `sites.front()`, whatever the direction of the fit.
The **true state** there is that of the associated particle on the plane of the site
(`particle_truth::digit_states`): from the first digit of the site that the particle owns, the state of the deposit
that set its TDC. If the particle owns no digit of the site, its crossing of the plane closest in time to the fitted
time of the site (to the true time of the first digit of the site if the track is not fitted). For the tracks of
`tracker_ideal_tracks` this is the state of the first digit of the particle on that plane, as in the study of issue 180.

## Fit quality

For the primary matches. A track has a **fit** if its status is not `not_fitted`.

- **Success rate**: tracks with status `ok` over the tracks with a fit.
- **dp/p** = (p_fit - p_true) / p_true at the start of the track, with p_fit = \|q\| / \|q/p\| from the state of the
  site and q the true charge.
- **Residuals** of x, y, tx, ty, q/p and t at the start of the track: fit - true (mm, slopes, 1/MeV, ns): the
  resolutions of position, angle and time.
- **Pulls** of the same: (fit - true) / sqrt(C_kk), with C the stored covariance of the site.
- **chi2/ndf**: the filter chi2 and the ndf stored in the track, for ndf > 0.
- **Correct left-right side**: on each site where the particle has a true state, for each digit of the site that it
  owns, the candidate of the two sides with the larger DAF weight is on the true side; equal weights are a failure.
  The true side is the sign of n . (P - W0), with P the true position on the plane, W0 the head of the wire and n = z x
  u (u from head to tail): the sign of the distance of closest approach of the Kalman library, the side +1 being
  `wire_side::left`. The number of the summary is the mean over the tracks of the fraction of each track.

In the summary, for dp/p, each residual (`residuals`) and each pull (`pulls`), over the tracks with status `ok`:

- **core mean and core sigma**: the mean and rms of the finite values, then up to 10 times the mean and rms of the
  values within 3 rms of the mean (it stops if fewer than two values are left). The same definition as the studies of
  [Tests and validation](../kalman/validation.md#fits-of-truth-assigned-tracks); it is not a Gaussian fit;
- **median** and **half width 16-84%**: (q84 - q16) / 2, quantiles linearly interpolated between the sorted values (the
  default of `numpy.quantile`);
- **tails**: the fraction of \|pull\| beyond 3; for dp/p and the residuals, the fraction of \|value - core mean\|
  beyond 3 core sigma.

The chi2/ndf median is the median with the same interpolation. The summary has these numbers for the groups `all`,
`along` and `against` (the direction of the fit with respect to the motion), `primary/along`, `primary/against`,
`secondary/...`, `<species>`, and `<species>/<primary or secondary>/<along or against>`.

## Hypothesis summaries

For each hypothesis summary of a primary match (`track::hypotheses`): its status, chi2/ndf, and at the start of the
track dp/p from its q/p and the pull of its q/p with its `qop_sigma`. In the summary, by true species and hypothesis:
the fits, the successes, the chi2/ndf median, and dp/p and the q/p pull as above. They are the input of the particle
identification.

## Electrons

For e⁺ and e⁻: the efficiency, the fraction of their tracks (primary matches and clones) not fitted with the count of
each reason (today all of them, with the reason of issue [174](https://baltig.infn.it/dune/sandreco/-/issues/174)), and,
for the fitted primary matches, dp/p in bins of the true fraction of energy radiated in the tracker (key
`binning.radiated_fraction`, 10 bins in [0, 1] in the reference). Two fractions are given, both between the first and
the last digit of the particle along its motion:

- **photon_fraction**: the energy of the photon daughters of the particle emitted in that time window, each of at least
  `electrons.photon_threshold` (10 MeV in the reference), over the energy of the particle at its first digit;
- **loss_fraction**: (E_first - E_last) / E_first, the energies from the true momentum on the planes of the first and
  last digit. It includes the ionisation.

**What the truth allows.** Two ways of measuring the radiation were checked on the particle-gun samples (1000
events of e⁻ at 250 MeV, 1 GeV and 4 GeV and e⁺ at 500 MeV), on the primary electron while it is in the drift volume:

- edep-sim does not keep every photon. A trajectory point of the electron at a bremsstrahlung step (process 2, subtype
  3) whose energy drop from the previous point is below 10 MeV has a stored photon at the same time in 0.1-6% of the
  cases; with a drop of 15-20 MeV in 71-91%, of 30-50 MeV in 92-99%, above 50 MeV in 98-99.6% (the drop includes the
  ionisation since the previous point, which blurs the edge). Below 10 MeV, the gamma threshold of edep-sim, a photon is
  kept only when one of its descendants left a recorded deposit: 2% (4 GeV) to 20% (250 MeV) of the stored photons in
  the window are below 1 MeV. The photon sum above 10 MeV is therefore complete and measures the hard radiation; it
  misses the soft radiation, 4500-12000 bremsstrahlung points per 1000 events with a median drop of 2-5 MeV.
- The momentum of the trajectory points is complete: the energy lost between two planes is exact. It includes the
  ionisation, which is not recorded: the deposits of the electron itself are those in the gas only (0.4-0.6 MeV per
  event), not those in the targets and frames. The energy lost minus the photons and the δ electrons is 40-51 MeV for
  the 5% of the electrons with the least of it and 66-70 MeV at the median for those that cross the tracker (98 MeV at
  250 MeV, where the electron curls and stops in it); it is the ionisation plus the soft radiation. Subtracting an
  expected ionisation needs an electron energy-loss model, which is the subject of issue 174.

Both fractions are in the ntuples and in the summary (`versus_photon_fraction`, `versus_loss_fraction`). The photon
fraction is the variable for the bias versus the radiation; the loss fraction is an upper bound of the radiated
fraction, by about 50-70 MeV of ionisation. For the primary electrons and positrons of the gun samples (e⁻ of 250 MeV,
1 and 4 GeV, e⁺ of 500 MeV) the median photon fraction is 0.44-0.48 (10% and 90% quantiles 0.05-0.12 and 0.75-0.93),
the median loss fraction 0.52-0.61 above 250 MeV and 0.99 at 250 MeV, where most of them stop in the tracker. The loss
fraction is NaN for 0.3-9% of them: the particle has no true state on the plane of its last digit, where it comes to
rest.

## Per true particle

The ntuple `particles` has one row per reconstructable particle: species, charge, primary or secondary, owned digits,
the stations with digits, momentum and polar angle at production and at its first digit, whether it is found, with the
purity and the clones, whether it stops in the tracker and the kind of volume of its last point, the two radiated
fractions, and the **vertex of its interaction**: with `genie` true, the GENIE vertex (`EvtVtx` of `sand::genie_reader`,
the event whose `InteractionNumber_` is that of the trajectory) and the PDG code of the target nucleus; otherwise the
first point of its primary ancestor. The kind of volume of the vertex is `mc_truth::end_volume_kind()` of the node found
there (target, drift cell, straw, other volume inside the tracker envelope, outside), and for a target its material from
the name of the node: C3H6 (`C3H6Target`), graphite (`CTarget`), or unknown (a target of a generic station).

## Output

The ROOT file holds:

- the ntuple `tracks`, one row per track: status and reason, fit hypothesis, directions, sites, hits, the associated
  particle, owned hits, purity and class (0 primary match, 1 clone, 2 fake), the true species, charge and origin,
  whether the particle is reconstructable, the true momentum and polar angle at the start of the track and at
  production, chi2, ndf, dp/p, the six residuals (`residual_x` ... `residual_t`) and pulls, the correct sides, the
  two radiated fractions, and per hypothesis summary its code, status, chi2/ndf, dp/p and q/p pull;
- the ntuple `particles` ([Per true particle](#per-true-particle));
- `efficiency_p`, `efficiency_theta` (TEfficiency, versus the momentum and polar angle at production), `fake_rate_p`,
  `clone_rate_p` (versus the true momentum at the start of the track);
- for the fitted primary matches the histograms `dp_over_p`, `pull_x`, `pull_y`, `pull_tx`, `pull_ty`, `pull_qop`,
  `pull_t`, `chi2_ndf` and `dp_over_p_vs_p`; `purity` of all the tracks; for e± `electron_photon_fraction` and
  `electron_loss_fraction` (reconstructable e±) and `electron_dp_over_p_vs_photon_fraction`,
  `electron_dp_over_p_vs_loss_fraction` (fitted primary matches).

The summary is a JSON object: `label`, `events`, `settings`, `tracks` and `tracks_by_species` ([Rates per
track](#rates-per-track)), `efficiency` by group, `fit` by group ([Fit quality](#fit-quality)), `hypotheses` by true
species and hypothesis, and `electrons`. A number that cannot be computed (no tracks in the group) is `null`.

**Why this format.** No module of the repository wrote histograms or ntuples before: the ROOT output goes through the
streamers, which write the data of the context. The validation numbers are not data of the context, so the module
writes its own file, opened at configuration (a path that cannot be written stops the job there) and written in its
destructor at the end of the job, as the streamers do with theirs. The summary is JSON because the framework already
reads and writes it (`ufw::json`) and a script can compare two of them without ROOT.

**When the files are written.** ufw creates one instance of a process per entry of the job's `run` list, configures
it once and runs all the entries in one thread, over the contexts one after the other; `ufw::process` has no
end-of-job call (only `configure()`, `run()` and the destructor), so the destructor is where the job ends for a
process. Two entries of the module in one job (two track collections, say) are two instances: each must name its own
`output.root` and `output.summary`, and a path already held by a living instance stops the job at configuration. A
failure to write at the end (a full disk, say) cannot stop the job any more: it is logged as an error and the files
may be incomplete.

## Seeds

The module `sand::tracker::seed_validation` (`src/processes/tracker/validation/seeds/`) is the sibling of
`tracker_validation` for the seeds of `sand::tracker::seed_finder` (issue 189; the algorithm and the measured numbers
are in `docs/tracker/pattern_recognition.md`, section "Seeds"). It uses the definitions above where they apply, with
the same functions of `validation_metrics.hpp`, and is bound by the same rule: validation only.

```json
{
  "sand::tracker::seed_validation" : {
    "min_purity" : 0.5,
    "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
    "label" : "gun_mu+_1000MeV",
    "output" : { "root" : "seeds_mu+_1000MeV.root", "summary" : "seeds_mu+_1000MeV.json" }
  },
  "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "seeds" : "tracker_seeds",
             "timeranges" : "tracker_timeranges" },
  "prods" : {}
}
```

Every key is required, as for `tracker_validation`; the reference configuration is
`config/tracker/seed_validation.json`:

<!-- reference table: seed_validation -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `min_purity` | 0.5 | - | The particle owns the majority of the hits of the seed: the usual definition of a match (issue 181, docs/tracker/validation.md). |
| `reconstructable.min_hits` | 10 | digits | Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the studies of issues 188, 189 and 190. |
| `reconstructable.min_stations_with_digits` | 2 | stations | Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the studies of issues 188, 189 and 190. |
| `label` | "" | - | A name of the sample in the summary; each job sets its own. |
| `output.root` | "seed_validation.root" | - | A file name; each job sets its own. |
| `output.summary` | "seed_validation.json" | - | A file name; each job sets its own. |
<!-- end of reference table -->

- **Association.** The hits of a seed are its distinct digits; the seed belongs to the particle that owns most of them
  ([Association](#association)); matched at purity >= `min_purity` (0.5). Among the matched seeds of a particle the one
  of highest purity is its primary match and the others are clones. Clones are expected: a particle that crosses many
  stations has several seeds, one per downstream station point not used by another seed.
- **Efficiency.** The fraction of reconstructable particles ([Reconstructable particles and
  efficiency](#reconstructable-particles-and-efficiency), same cut) with at least one matched seed: in total, for
  primaries and secondaries, per species, and versus momentum and polar angle at production. A reconstructable particle
  with digits in only two stations cannot have a seed (three stations are needed): it counts in the denominator.
- **Seeds per particle**: the matched seeds of each reconstructable particle (mean and median). **Fake seeds**: seeds
  not matched; the fake rate is their fraction of all seeds.
- **Quality failures** (`seeds.quality_failures`): the seeds whose `kalman::seed_quality()`, recomputed with a session
  of the engine (so the job needs `sand::tracker::kalman::engine` in its globals), does not return the status ok. A
  seeder drops such seeds, so the count is 0 for one that keeps the contract of the seeds.
- **Residuals and pulls.** For every matched seed (primary match or clone) whose particle crosses the seed plane: seed
  minus true state of x, y, tx, ty, q/p and t on that plane (`mc_truth::particle_truth::crossing_at()`, the crossing
  closest in time to the seed), and the pulls with the diagonal of the seed covariance. A matched seed whose most
  downstream point was made by another particle has no true state on its plane (`with_truth` counts the others).
  Per group: core mean and core sigma ([Fit quality](#fit-quality)), median, half width of the central 68% (16-84%),
  and `tail_3`, the fraction of |x| beyond 3. Also: **dp/p** with p = |q| / |q/p| and the fraction within 20%,
  **charge correct** (sign of q/p), and the fractions of seeds with |t - t_true| within 2 and 5 ns.
- **Time separation.** For each pair of matched seeds of one window, the time difference dt against
  sigma = sqrt(C_tt,a + C_tt,b), and the true difference. Pairs of seeds of different interactions (the interaction of
  the top ancestor of the particle) measure how well the seed time separates interactions that share a window: median
  |dt|, median sigma, median significance |dt| / sigma, and the fractions above 3 and 5 sigma. Pairs of the same
  interaction give the reference.

The ROOT file holds the ntuples `seeds` (one row per seed: association, class, state, sigma, truth, residual and pull
of each parameter, dp/p, quality), `particles` (one row per reconstructable particle: species, origin, interaction,
digits, stations, momentum and angle at production, found, seeds) and `pairs`, and the efficiencies `efficiency_p` and
`efficiency_theta`. The JSON summary holds `seeds`, `efficiency` by group, `efficiency_versus_momentum` and
`efficiency_versus_theta`, `matched` by group, `matched_versus_momentum`, `windows`, `windows_with_two_interactions`
(windows with matched seeds of two or more interactions),
`pairs_same_interaction` and `pairs_different_interactions`. The framework test `412_tracker_seed_finder` runs the
module on the test sample of the image and `412_tracker_seed_validation_output` checks the two files.
