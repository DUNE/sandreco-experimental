# Tracker: validation against the Monte Carlo truth

The module `sand::tracker::track_validation` (`src/processes/tracker/validation/track_validation/`) compares a
collection of tracks with the Monte Carlo truth of the event: which true particle each track belongs to, how many true
particles are found, how many tracks are clones or fakes, and how well the fit measures the state at the start of the
track. The tracks are those of `track_fitter`, made from the candidates of the track finder or from the [ideal
candidates](#ideal-candidates), with the true hits. This page defines every number it gives. The requirements and output
names are in the Doxygen block of the module.

It is a validation module: it reads the truth library `sand_tracker_mc_truth`, which no reconstruction component may use
(the ctest `mc_truth_boundary`; allow-list in `tests/code_rules/check_mc_truth_boundary.py`). The functions that
implement the definitions are in the library `sand_tracker_validation_truth_comparison` (`src/data/tracker/validation`:
`association.hpp`, `comparison.hpp`, `statistics.hpp`, `output_files.hpp`), offered by the global
`sand::tracker::validation::truth_comparison` and shared with the seed validation; the energy lost by a true particle
is in `energy_loss.hpp`, a file of the module. The standalone test `validation_truth_comparison` checks the library and
the global, `track_validation` the configuration and the files of the module and the energy loss.

## Running it

After the digitization, `hit_builder` and the step that makes the tracks, with the global
`sand::tracker::validation::truth_comparison` in "globals":

```json
"globals" : {
  "sand::tracker::validation::truth_comparison" : { "min_purity" : 0.5 }
}
```

```json
{
  "sand::tracker::track_validation" : {
    "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
    "electrons" : { "photon_threshold" : 10.0 },
    "genie" : false,
    "fit" : "own_mass",
    "label" : "gun_mu+_1000MeV",
    "output" : { "root" : "gun_mu+_1000MeV.root", "summary" : "gun_mu+_1000MeV.json" },
    "binning" : { "momentum" : [40, 0.0, 4000.0], "theta" : [36, 0.0, 3.141592653589793],
                  "dp_over_p" : [200, -0.5, 0.5], "pull" : [100, -10.0, 10.0], "chi2_ndf" : [100, 0.0, 10.0],
                  "purity" : [20, 0.0, 1.0001], "radiated_fraction" : [10, 0.0, 1.0] }
  },
  "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "tracks" : "tracker_tracks" },
  "prods" : {}
}
```

A track has three fits, and the key `fit` chooses the one that is validated: `"own_mass"`, with the mass of the true
particle (as a pion for a particle that is not a muon, a pion or a proton), or `"pion"`, for every track. The first is
for the quality of the fit, the second for the chain as it is, where the particle is not known.

Every key is required; a missing key, a wrong type or a value out of range stops the job at configuration with
`std::invalid_argument` ([Configuration of the chain](configuration.md)). The keys, with their type, unit, range,
reference value and justification, are in the Configuration section of the Doxygen block of the module
(`src/processes/tracker/validation/track_validation/track_validation.cpp`), and `min_purity` in that of the global
(`src/data/tracker/validation/truth_comparison.hpp`); a job sets its own label and output files.

The module writes a ROOT file with histograms and two ntuples, and a JSON summary of the main numbers of the job (one
sample). Both are written at the end of the job. The script `tools/validation_summary.py` compares two
summaries (`compare a.json b.json`: every number that differs) or prints a Markdown table of a group of fits over
several summaries (`table --group primary *.json`). The framework test `509_tracker_validation` runs the module
after `track_fitter` on the test sample of the image, and `509_tracker_validation_output` checks the two files.

## Ideal candidates

`sand::tracker::ideal_candidates` (`src/processes/tracker/validation/ideal_candidates/`) writes one
`sand::tracker::track_candidate` for each true charged particle, as a perfect track finder would: its hits, up to the
plane before it turns back in z, and its true state on the plane of the last one, moved by random errors of known size.
The state is taken at the first hit on that plane, because a particle that curls there can have turned back at the last
one: in 5% of the particles of a study (1006 candidates: single interactions, spills, muon and pion guns at 1 GeV) the
last hit has p_z opposite to the order of the hits. The particle is the proton for a proton and the pion for any other;
electrons and positrons are left out. `track_fitter` reads these candidates or those of the track finder in the
same way, so that it can be tested on perfect hits and on the hits of the chain.

```json
{
  "sand::tracker::ideal_candidates" : {
    "min_hits" : 7,
    "smearing" : { "position" : 1.0, "slope" : 0.01, "qop_relative" : 0.1, "time" : 2.0 }
  },
  "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "slices" : "tracker_slices" },
  "prods" : { "candidates" : "ideal_candidates" }
}
```

The random engine is one for the whole job: a job with this module has other digits, from its second event on, than the
same job without it. To compare the two, read the same stored digits. The framework test
`507_tracker_ideal_candidates` checks the candidates against the truth.

## Truth of the digits

From `sand::tracker::mc_truth::make_event_truth()` (the
[README](../../src/data/tracker/validation/mc_truth/README.md) of the library): each digit has an **owner**, the
particle that set its TDC (the particle of its earliest signal). A digit with signals of other particles is
**shared**: it still belongs to its owner only. The true particles are the charged particles of the particle table that
own at least one digit.

## Association

The **hits** of a track are all those in its list, also those with a weight of 0.

- Each track is associated with the particle that owns the largest number of its hits. A shared digit counts for its
  owner only; a digit without an owner counts in the hits only. Among particles with the same count, the lowest track
  id is taken.
- **Hit purity**: the number of hits owned by that particle over the hits of the track.
- **Matched**: purity at least `min_purity`, the one key of the global `sand::tracker::validation::truth_comparison`,
  the same for the tracks and the seeds.
- **Primary match** of a particle: among the matched tracks of that particle, the one with the highest purity, then
  the most owned hits, then the first in the collection.
- **Clone**: a matched track that is not the primary match of its particle.
- **Fake**: a track that is not matched; no particle reaches the threshold.

## Reconstructable particles and efficiency

A true particle is **reconstructable** if it is charged and owns at least `reconstructable.min_hits` digits in at least
`reconstructable.min_stations_with_digits` **stations with digits**. The stations with digits of a particle are the
tracker stations where it owns at least one digit (the station of the wire of the digit, by its index along z,
`sand::geoinfo::tracker_info::place()` of the wire), not every station it crosses: a station crossed without an owned
digit does not count.

The **efficiency** is the fraction of the reconstructable particles that have a primary match. It is given in total,
per species (`mu+`, `pi-`, `proton`, ...: the names of the particle table), for the primary particles of edep-sim (no
parent trajectory) and the secondaries, and versus the momentum and the polar angle at production (the initial
momentum of the trajectory; the polar angle from +z).

## Rates per track

Over all the tracks of the collection: the **clone rate** and the **fake rate** (clones or fakes over all tracks) and
the mean hit purity; in total and by the species of the associated particle (`none` if no hit has an owner). Versus
momentum, the true momentum of the associated particle at the start of the track.

## Start of the track

The **start of the track** is its first plane along the motion. The **true state** there is that of the associated
particle (`particle_truth::digit_states`): from the first digit of the track on that plane that the particle owns, the
state of the deposit that set its TDC. If the particle owns none, its crossing of the plane closest in time to the
fitted time (to the true time of the first digit of the plane if the fit failed).

**The true momentum can be wrong where the material is not uniform.** edep-sim stores few points of a trajectory, and
the momentum between two of them is interpolated linearly in the length. Example, the proton of the second event of the
framework test 506: it leaves the graphite of a frame just before its first digit. The stored points are 531 MeV/c in
the frame and 403 MeV/c 107 mm further. The interpolation gives 490 MeV/c at the first digit; the material crossed gives
about 416 MeV/c, and the fit 410 ± 6 MeV/c. The pull of q/p is 10.5 against the first and about 1 against the second.

## Fit quality

For the primary matches, on the fit chosen with `fit`.

- **Success rate**: the tracks whose fit succeeded, over all. A candidate that `track_fitter` discarded has no track and
  is not counted here: its log gives their number.
- **dp/p** = (p_fit - p_true) / p_true at the start of the track, with p_fit = \|q\| / \|q/p\| from the state of the
  fit and q the true charge.
- **Residuals** of x, y, tx, ty, q/p and t at the start of the track: fit - true (mm, slopes, 1/MeV, ns): the
  resolutions of position, angle and time.
- **Pulls** of the same: (fit - true) / sqrt(C_kk), with C the stored covariance.
- **chi2/ndf**: the chi2 and the ndf stored in the fit, for ndf > 0.
- **Correct left-right side**: on each plane where the particle has a true state, for each digit of the plane that it
  owns, the side of the hit is the true one. A hit with a weight of 0 has no side and is a failure.
  The true side is the sign of n . (P - W0), with P the true position on the plane, W0 the head of the wire and n = z x
  u (u from head to tail): the sign of the distance of closest approach of the Kalman library, the side +1 being
  `wire_side::left`. The number of the summary is the mean over the tracks of the fraction of each track.

In the summary, for dp/p, each residual (`residuals`) and each pull (`pulls`), over the fits that succeeded:

- **core mean and core sigma**: the mean and rms of the finite values, then up to 10 times the mean and rms of the
  values within 3 rms of the mean (it stops if fewer than two values are left). The same definition as the studies of
  [Tests and validation](../kalman/validation.md#fits-of-truth-assigned-tracks); it is not a Gaussian fit;
- **median** and **half width 16-84%**: (q84 - q16) / 2, quantiles linearly interpolated between the sorted values (the
  default of `numpy.quantile`);
- **tails**: the fraction of \|pull\| beyond 3; for dp/p and the residuals, the fraction of \|value - core mean\|
  beyond 3 core sigma.

The chi2/ndf median is the median with the same interpolation. The summary has these numbers for the groups `all`,
`primary`, `secondary`, `<species>`, `<species>/primary` and `<species>/secondary`.

## Fits as each particle

For each of the three fits of a primary match (muon, pion, proton), whatever the key `fit`: its status, chi2/ndf, and
dp/p and the pull of q/p at the start of the track. In the summary (`hypotheses`), by true species and particle of the
fit: the fits, the successes, the chi2/ndf median, and dp/p and the q/p pull as above. They are the input of the
particle identification.

## Electrons

For e⁺ and e⁻: the efficiency, and, for the fitted primary matches, dp/p in bins of the true fraction of energy
radiated in the tracker (key `binning.radiated_fraction`). They are fitted like the other particles, without the energy
that they radiate: with `"own_mass"` as pions. Two fractions are given, both between the first and the last digit of the
particle along its motion:

- **photon_fraction**: the energy of the photon daughters of the particle emitted in that time window, each of at least
  `electrons.photon_threshold`, over the energy of the particle at its first digit;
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

- the ntuple `tracks`, one row per track: of the fit chosen with `fit`: status (1 succeeded, 2 failed) and its reason
  (`status_reason`), planes (`sites`), hits, the associated particle, owned hits, purity and class (0 primary match, 1
  clone, 2 fake), the true species, charge and origin, whether the particle is reconstructable, the true momentum and
  polar angle at the start of the track and at production, chi2, ndf, dp/p, the six residuals (`residual_x` ...
  `residual_t`) and pulls, the correct sides, the two radiated fractions, and for each of the three fits its particle,
  status, chi2/ndf, dp/p and q/p pull;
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

**When the files are written.** ufw creates one instance of a process per entry of the job's `run` list, configures it
once and runs all the entries in one thread, over the contexts one after the other; `ufw::process` has no end-of-job
call (only `configure()`, `run()` and the destructor), so the destructor is where the job ends for a process. Two
entries of the module in one job (two track collections, say) are two instances: each must name its own `output.root`
and `output.summary`, and a path already held by a living instance stops the job at configuration. The registry of the
paths (state of the global `truth_comparison`, claimed through `output_files.hpp` of the library) is one for the track
and the seed validation: a seed validation cannot write a file of a track validation either. A failure to write at the
end (a full disk, say) cannot stop the job any more: it is logged as an error and the files may be incomplete.

## Seeds

The module `sand::tracker::seed_validation` (`src/processes/tracker/validation/seed_validation/`) is the sibling of
`track_validation` for the seeds of `sand::tracker::seed_finder` (issue 189; the algorithm and the measured numbers
are in `docs/tracker/pattern_recognition.md`, section "Seeds"). It uses the definitions above where they apply, with the
same functions of the library `sand_tracker_validation_truth_comparison` and the same global, and is bound by the same
rule: validation only.

```json
{
  "sand::tracker::seed_validation" : {
    "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
    "label" : "gun_mu+_1000MeV",
    "output" : { "root" : "seeds_mu+_1000MeV.root", "summary" : "seeds_mu+_1000MeV.json" }
  },
  "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "seeds" : "tracker_seeds",
             "slices" : "tracker_slices" },
  "prods" : {}
}
```

Every key is required, as for `track_validation`; the keys, with their type, unit, range, reference value and
justification, are in the Configuration section of the Doxygen block of the module
(`src/processes/tracker/validation/seed_validation/seed_validation.cpp`).

- **Association.** The hits of a seed are its distinct digits; the seed belongs to the particle that owns most of them
  ([Association](#association)); matched at purity >= `min_purity`. Among the matched seeds of a particle the one
  of highest purity is its primary match and the others are clones. Clones are expected: a particle that crosses many
  stations has several seeds, and seeds can share hits.
- **Efficiency.** The fraction of reconstructable particles ([Reconstructable particles and
  efficiency](#reconstructable-particles-and-efficiency), same cut) with at least one matched seed: in total, for
  primaries and secondaries, per species, and versus momentum and polar angle at production. A reconstructable particle
  with digits in only two stations cannot have a seed (three stations are needed): it counts in the denominator.
- **Seeds per particle**: the matched seeds of each reconstructable particle (mean and median). **Fake seeds**: seeds
  not matched; the fake rate is their fraction of all seeds.
- **Chi2 and ndf** of each seed are those that the seed finder stored; the module does not
  recompute them. The check of `512_tracker_seed_finder` verifies them on every
  stored seed. Until issue 207 the summary had `seeds.quality_failures`, the stored seeds whose quality, recomputed,
  failed (always 0); the key no longer exists.
- **Residuals and pulls.** For every matched seed (primary match or clone) whose particle crosses the seed plane: seed
  minus true state of x, y, tx, ty, q/p and t on that plane (`mc_truth::particle_truth::crossing_at()`, the crossing
  closest in time to the seed), and the pulls with the diagonal of the seed covariance. A matched seed whose most
  downstream point was made by another particle has no true state on its plane (`with_truth` counts the others). Per
  group: core mean and core sigma ([Fit quality](#fit-quality)), median, half width of the central 68% (16-84%), and
  `tail_3`: for the pulls the fraction of |x| beyond 3, for the residuals and dp/p the fraction of |x - core mean|
  beyond 3 core sigmas, as in the track validation (until issue 207 the seed validation counted every tail on the
  values, so beyond 3 mm, 3 ns or 3 1/MeV for the residuals). Also: **dp/p** with p = |q| / |q/p| and the fraction
  within 20%, **charge correct** (sign of q/p), and the fractions of seeds with |t - t_true| within 2 and 5 ns.
- **Time separation.** For each pair of matched seeds of one slice, the time difference dt against
  sigma = sqrt(C_tt,a + C_tt,b), and the true difference. Pairs of seeds of different interactions (the interaction of
  the top ancestor of the particle) measure how well the seed time separates interactions that share a slice: median
  |dt|, median sigma, median significance |dt| / sigma, and the fractions above 3 and 5 sigma. Pairs of the same
  interaction give the reference.

The ROOT file holds the ntuples `seeds` (one row per seed: association, class, state, sigma, truth, residual and pull
of each parameter, dp/p, quality), `particles` (one row per reconstructable particle: species, origin, interaction,
digits, stations, momentum and angle at production, found, seeds) and `pairs`, and the efficiencies `efficiency_p` and
`efficiency_theta`. The JSON summary holds `seeds`, `efficiency` by group, `efficiency_versus_momentum` and
`efficiency_versus_theta`, `matched` by group, `matched_versus_momentum`, `slices`, `slices_with_two_interactions`
(slices with matched seeds of two or more interactions),
`pairs_same_interaction` and `pairs_different_interactions`. The framework test `512_tracker_seed_finder` runs the
module on the test sample of the image and `512_tracker_seed_validation_output` checks the two files.
