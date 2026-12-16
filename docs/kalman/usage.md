# Kalman filter: using the library

How a reconstruction module uses the library: the two targets, the engine and the session, the configuration of the
engine, an example of a fit in a module, and what is public interface. The physics is described in the other pages
of the [Kalman filter library](README.md).

The [job flow diagram](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_job.md) (Mermaid, rendered
by GitLab only) shows what a job builds before a module fits a track: the geometry, `sand::geoinfo`,
`sand::material_table`, the engine with its material, one session per module and thread, and the fit of each track.

## Library structure

What the library does not do:

- no pattern recognition: it does not decide which digits belong to a track. The caller gives it the candidate
  measurements of one track; the deterministic annealing filter weighs them, the two sides of each wire included
  ([Deterministic annealing filter](daf.md));
- no digit reading and no geometry access: it knows nothing about digits or about the geometry service. The
  reconstruction modules read the digits and the wire descriptions, build the inputs described in these pages and call the
  library, so a change in the digit format or in the geometry only affects the modules;
- no configuration in the functions: they take field, material, calibration and settings as arguments. The shared
  configuration (reconstruction calibration, propagation settings, settings of the deterministic annealing filter) is
  held by the engine, a complex data object configured once per job; the field is the one of `sand::geoinfo`, and the
  material is chosen by the `"material_model"` key of the engine ([Engine and session](#engine-and-session)).

The library is two targets in `src/data/tracker/kalman/`, with headers included as `<kalman/...>`:

- the core, `sand_tracker_kalman`: `state.hpp`, `particle.hpp`, `propagator.hpp`, `material.hpp`, `measurement.hpp`,
  `filter.hpp`, `track.hpp`, `daf.hpp` and `session.hpp`. It takes the field as a `sand::field_probe`, the material as
  a `sand::material_probe`, the wire as a `wire_geometry`, the particle as a `particle_hypothesis`, and the calibration
  and settings as values. It depends on ROOT `SMatrix` (`ROOT::MathCore`), on the CLHEP units and constants of the
  Geant4 installation (header only), on `sand_magnetic_field` and on the types of the material component,
  `sand_material` ([src/data/common/material](../../src/data/common/material/README.md)); not on the geometry, nor on
  the material table (`sand_material_table`, which links the geometry and the Geant4 materials library), nor on the
  particle table, so its tests load no geometry;
- the engine layer, `sand_tracker_kalman_engine`: `engine.hpp` (the complex data object), `hypothesis.hpp`
  (`hypothesis_from_pdg()`), `station_material.hpp` (`station_material_budget`, [Material models](propagation.md#material-models)), `tracker_hit.hpp`
  (`make_hit()`, the tracker hit of a digit) and `track_conversion.hpp` (the conversions between `kalman::track` and
  `sand::tracker::track`, [Conversion to tracker::track](#conversion-to-trackertrack)). It depends on the core, on `sand_geoinfo`, on
  `sand_particle_table` and on `sand_material_table`.

Both use ufw, through the helper that declares the complex data libraries. A reconstruction module links
`sand_tracker_kalman_engine`, which brings the core.

## Engine and session

The seeder, the combinatorial track finder, the fit and smoother and the vertex fit all need the same magnetic field,
reconstruction calibration and propagation settings. Two objects hold them: the engine and the session. A third, the
track, is what the session fits.

**Engine.** Header `engine.hpp`, target `sand_tracker_kalman_engine`. `sand::tracker::kalman::engine` is a global,
unique complex data object: configured once per job, and every module sees the same instance. It owns the
configuration (`calibration()`, `propagator_settings()`, `daf_settings()`) and a pointer to the field of
`sand::geoinfo`, which it gets from the context in its constructor. It has no field of its own. If `sand::geoinfo` has
no field, the construction fails with a message that says to configure its `"field_model"` key.

The engine also owns the material description chosen by its `"material_model"` key ([Configuration](#configuration)), built at
construction: a `station_material_budget` for `"stations"`, nothing for `"none"`. `material()` returns it (null for
`"none"`).

The engine is immutable after construction, so many modules and threads can read it at once. For this reason it holds
no lookup state: no field probe and no material probe. It neither propagates nor fits. It makes sessions with
`make_session()`, which binds a field probe and, if the engine has a material, a material probe in each of them, and
copies its settings into them.

**Session.** Header `session.hpp`, target `sand_tracker_kalman` (the core). `sand::tracker::kalman::session` is the
working instance of the fit for one caller. It holds its own `sand::field_probe`, its own `sand::material_probe` when
the engine has a material (`has_material()`), and copies of the calibration, of the propagation settings and of the
settings of the deterministic annealing filter. It does the operations that use them: `propagate(state, z_target,
hyp)`, `wire_time(state, wire, side)` and `fit(track, seed)`, which call the free functions `propagate()`,
`wire_time()` and `daf_fit()` with these arguments. `propagate()` and `fit()` use the material of the session; a
session without material (`"none"`) propagates in the field only, exactly as the field-only `propagate()`, and fits as
`daf_fit()` with an empty `sand::fixed_material_budget`.

Multiple scattering takes the logarithm of the Highland formula on the radiation lengths traversed by the track,
which need no configuration: `fit()` computes them once per track from the material along the seed line between the
first and the last site, and returns them in `daf_result::traversed_radiation_lengths`; `propagate()` uses the
material of that propagation, from the plane of the state to `z_target`
([Process noise matrix Q](propagation.md#process-noise-matrix-q)).

The overloads `propagate(state, z_target, hyp, material)` and `fit(track, seed, material)` take a
`sand::material_probe` given by the caller ([Material effects](propagation.md#material-effects)) and ignore the material of the session: the tests and the
studies use them with a `sand::fixed_material_budget`. The caller keeps that probe, bound to a
`sand::material_budget`, with the same rules as the session. The rules:

- one per module and per thread, kept as a member of the module, made at the first event; it does not pass between
  modules;
- movable, not copyable, as `sand::field_probe` and `sand::material_probe`; a move moves both probes;
- it must not outlive the engine (which owns the material) and `sand::geoinfo`, both global data of the job;
- a default-constructed or moved-from session is unbound and has no material: `operator bool` and `has_material()`
  are false, and `propagate()`, `wire_time()`, `fit()`, `calibration()`, `propagator_settings()` and `daf_settings()`
  throw `std::logic_error`.

A session can also be built directly, `session(probe, propagator_config, reco_calibration, daf_config)` without
material or `session(probe, material, propagator_config, reco_calibration, daf_config)` with a material probe, both
bound: this is what the standalone tests do, without geometry.

**Track.** Header `track.hpp`, target `sand_tracker_kalman` (the core). `sand::tracker::kalman::track` is the track
that the core fits. It is internal to the Kalman library: it is not ufw data and does not pass between modules. The
module that fits converts it to `sand::tracker::track` ([Conversion to tracker::track](#conversion-to-trackertrack)). Its members:

| Member | Input or result | Content |
|--------|-----------------|---------|
| `hypothesis` | input | particle hypothesis, `particle_hypothesis` (mass and \|q\|, [State x and covariance C](conventions.md#state-x-and-covariance-c)) |
| `sites` | input | sites with their competing candidates, ordered along the motion, or against it for a fit against the motion ([Fit direction](daf.md#fit-direction)) |
| `initial_weights` | input, optional | weights of the first pass, one per candidate; empty: those of the configuration ([Initial weights](daf.md#initial-weights)) |
| `fit` | result | `daf_result`: smoothed states, weights, residuals, skipped sites, chi2, smoothed chi2, ndf, passes, convergence, in the order of the sites as given, and the direction of the fit |

The particle hypothesis is in the track, not in the session: one session fits tracks with different hypotheses.

`session::fit(track, seed)` runs the [deterministic annealing filter](daf.md) on the track, with the probes,
the calibration, the propagation settings and the DAF settings of the session. It is not `const`, because the probes
keep lookup state. The seed is the starting state with its covariance. `fit(track, seed, material)` does the same with
the material given by the caller. It returns a `daf_outcome`. `track.fit` is valid only if the outcome is `ok()`, and
each fit overwrites it.

**Fit direction.** Both overloads take the direction of the fit as their last argument, `fit_direction::along_motion`
by default: `fit(track, seed, fit_direction::against_motion)` fits the sites given from the last one the particle
crosses to the first, from a seed on the last one ([Fit direction](daf.md#fit-direction)). Without the argument the
fit is the one along the motion, bit for bit as before the argument existed. There is no configuration key: the
direction is chosen per track by the caller, the module that does the final fit.

The rule recommended to that module, from the studies of [Fit direction](validation.md#fit-direction):

- fit along the motion by default: for the tracks that leave the tracker the two directions agree, and along the
  motion the state on the first site is better for hadrons with a kink (a hadronic scattering of more than 50 mrad);
- fit against the motion when the fit along the motion fails, or when the track stops in the tracker. Along the
  motion the stopping protons mostly fail, and those that succeed have a biased momentum;
- the test for a stopping track must use reconstructed quantities, for example the kinetic energy on the last site
  from a fit against the motion, or from the seed, compared with the energy lost in about one station. The
  length of the track alone is not a criterion: about a quarter of the pions, and of the protons of 500-750 MeV, end
  inside the tracker in an inelastic interaction, and those are the tracks with the kinks;
- against the motion the seed is on the last site and needs a q/p within about 10-50%; the q/p errors of the
  stopping protons are too small until the straggling is added (issue [170](https://baltig.infn.it/dune/sandreco/-/issues/170)).

The operations that use neither the field nor the calibration stay free functions: `wire_position()`, `update()`,
`smooth()`. The free `propagate()`, `wire_time()` and `daf_fit()` stay available with explicit arguments.

Since the library is compiled once, every module runs the same code, instead of its own copy of header-only functions
(which could give slightly different numerical results).

## Supported particle hypotheses

The energy loss of the library is that of heavy charged particles: Bethe-Bloch, its Bohr variance, no bremsstrahlung
([Material effects](propagation.md#material-effects)). The supported hypotheses are:

- muons, charged pions, charged kaons, protons and antiprotons, and any other charged particle of the particle table
  with a mass of at least 10 MeV;
- the light nuclei of the extra table `particle_table/light_nuclei.json` (deuteron, triton, He3, alpha), with their
  charge, |q| = 1 or 2.

Electrons and positrons are rejected until their energy-loss model exists (issue
[174](https://baltig.infn.it/dune/sandreco/-/issues/174)), with `std::invalid_argument`, a usage error and not an
outcome of the fit:

- `hypothesis_from_pdg()` rejects the PDG codes 11 and -11, so a job or module that asks for an electron fit fails at
  once;
- the core rejects any `particle_hypothesis` with a mass below `s_min_heavy_particle_mass` = 10 MeV (`material.hpp`),
  also one built by hand, at the entry of `daf_fit()` (every `session::fit()`, with or without material) and of
  `propagate()` with material, before any computation, and where the energy-loss model is chosen
  (`energy_loss_model()`, `material_step()`, `material_step_mixture()`). The threshold is far from both the electron
  (0.511 MeV) and the muon (105.7 MeV); it also rejects the entries of ROOT's table that are not tracks, the u and d
  quarks and diquarks and the diffractive states of mass 0 (PDG 210, 2210).

The field-only `propagate()` (and `session::propagate()` in a session without material) uses the hypothesis only for
the time of flight and accepts any mass >= 0. Issue 174 lifts both rejections. The limit is listed in
[Known limits and planned extensions](propagation.md#known-limits-and-planned-extensions).

## Configuration

The engine is configured in the `"globals"` section of the job. It needs `sand::geoinfo` with a field, and
`sand::root_tgeomanager` for the geometry; with the `"stations"` material model it needs `sand::material_table` too;
modules that call `hypothesis_from_pdg()` need `sand::particle_table`, with the extra table for the light nuclei.
Every key of the engine is required:

```json
"globals" : {
  "sand::root_tgeomanager" : { "geometry" : "..." },
  "sand::geoinfo" : { "field_model" : { "type" : "uniform", "value" : [0.6, 0.0, 0.0] } },
  "sand::material_table" : {},
  "sand::particle_table" : { "extra_table" : "particle_table/light_nuclei.json" },
  "sand::tracker::kalman::engine" : {
    "calibration" : { "drift_velocity" : 0.05, "wire_velocity" : 200.0,
                      "time_resolution" : 3.5, "t0_offset" : 0.0 },
    "propagator" : { "max_step" : 50.0, "max_slope" : 1000.0 },
    "daf" : { "temperatures" : [81, 81, 9, 4, 1, 1], "chi2_cut" : 9.0, "max_iterations" : 10,
              "convergence_threshold" : 0.001, "min_weight" : 0.001, "anneal_variance" : true,
              "initial_weights" : "equal", "final_prior_scale" : 1e4 },
    "material_model" : { "type" : "stations" }
  }
}
```

| Parameter Name                | Type       | Unit  | Description                                                       |
|-------------------------------|------------|-------|-------------------------------------------------------------------|
| `calibration.drift_velocity`  | `double`   | mm/ns | Drift velocity assumed by the reconstruction.                     |
| `calibration.wire_velocity`   | `double`   | mm/ns | Signal propagation speed along the wire.                          |
| `calibration.time_resolution` | `double`   | ns    | Total resolution sigma_t on the measured time ([Measurement noise V](measurement_update.md#measurement-noise-v)).      |
| `calibration.t0_offset`       | `double`   | ns    | Fixed electronics offset.                                         |
| `propagator.max_step`         | `double`   | mm    | Maximum Runge-Kutta step.                                         |
| `propagator.max_slope`        | `double`   |       | Propagation fails if \|tx\| or \|ty\| exceed it.                    |
| `daf.temperatures`            | `double[]` |       | Annealing schedule, one pass per temperature ([Deterministic annealing filter](daf.md)).      |
| `daf.chi2_cut`                | `double`   |       | Cutoff chi2 of the weights.                                       |
| `daf.max_iterations`          | `int`      |       | Maximum number of extra passes at T = 1.                          |
| `daf.convergence_threshold`   | `double`   |       | Converged when no weight changes by more than this.               |
| `daf.min_weight`              | `double`   |       | Candidates with a weight not above it are left out of the update. |
| `daf.anneal_variance`         | `bool`     |       | Update with variance T V / w; false: V / w.                       |
| `daf.initial_weights`         | `string`   |       | Weights of the first pass: `"equal"` or `"prediction"`.           |
| `daf.final_prior_scale`       | `double`   |       | Factor on the seed covariance in the final pass; 1: no final pass. |
| `material_model.type`         | `string`   |       | Material of the sessions: `"stations"` or `"none"`.               |

The material models:

| `type` | Material of the sessions | Needs |
|--------|--------------------------|-------|
| `"stations"` | the layers of the tracker stations, `station_material_budget` ([Material models](propagation.md#material-models)) | `sand::material_table` in `"globals"` |
| `"none"` | no material: propagation in the field only | |

`"material_model"` accepts no other key than `"type"`. A missing `"material_model"`, a missing or unknown `"type"`,
or another key inside it is an error, with messages like those of the other keys: the error for a missing key names
that key, the error for an unknown `"type"` lists the two accepted values, and the error for another key names that
key and the `material_model` configuration. A new type (a material that walks the ROOT geometry,
[Material models](propagation.md#material-models)) is one more branch of `make_material_budget()` in `engine.cpp`.

Velocities, resolution, step and slope must be positive. The temperatures, the cutoff, the convergence threshold and
the final prior scale must be positive, `max_iterations` a non-negative integer and `anneal_variance` a boolean. The
DAF settings must also pass `check()` ([Settings](daf.md#settings)): `min_weight` in [0, 1), `final_prior_scale` at least 1. The engine has no `"field"` key: the field is configured by
the `"field_model"` key of `sand::geoinfo` (`docs/geoinfo.md`), and a `"field"` key in the engine is an unknown key.

The parameters of `reco_calibration` (drift velocity, wire velocity, time resolution, time offset) are what the
reconstruction assumes. They are kept separate from the parameters of the digitization, even when they have the
same values.

**No defaults in the code.** The structs that carry the parameters (`reco_calibration`, `propagator_config`,
`daf_config`) have no default member values, `propagate()` has no default settings argument (it throws if `max_step` or `max_slope` is not
positive, as in a value-initialised `propagator_config`), and every key of the configuration is required: a missing
key is an error that names it with its full path (for example `calibration.drift_velocity`), and unknown keys are rejected, so
a misspelt key is an error and not a silent default. Code that builds the structs directly (tests, standalone tools)
sets every member. The rule applies to configuration parameters, not to function arguments: the weight of `update()`
defaults to 1 ([Gain K and update](measurement_update.md#gain-k-and-update)). Physical constants come from CLHEP ([Units, frame and field](conventions.md#units-frame-and-field)), masses and charges from the particle
table (`hypothesis_from_pdg`). The only fixed numbers are `s_wire_plane_tolerance` ([Measurement prediction h](measurement_update.md#measurement-prediction-h)) and the empirical
constants of the Highland formula, `s_highland_e0` and `s_highland_log_coefficient` ([Process noise matrix Q](propagation.md#process-noise-matrix-q)).

## How a module uses it

A process links `sand_tracker_kalman_engine` in its CMakeLists, keeps a session as a member and makes it at the
first event. One step of a forward fit, as a reconstruction module would write it (steps 1 to 3 of [The Kalman filter in brief](kalman_in_brief.md)), and
then the fit of a whole track with the deterministic annealing filter:

```cpp
#include <kalman/engine.hpp>
#include <kalman/hypothesis.hpp>

using namespace sand::tracker::kalman;

session m_kf; // member of the process, unbound until the first event

// in run()
if (!m_kf) {
  m_kf = instance<engine>().make_session();
}
auto const& cal = m_kf.calibration();
auto const hyp  = hypothesis_from_pdg(instance<sand::particle_table>(), 13); // muon: mass and |q| = 1

wire_geometry const w(head, tail);   // ends from the wire description of the geometry service
double tdc;                          // from the digit
int side;                            // left-right hypothesis

auto prop = m_kf.propagate(current, w.z(), hyp); // with the material of the engine ("material_model")
if (!prop) {
  // track lost
}
auto const pred = m_kf.wire_time(prop->out, w, side);
auto const upd  = update(prop->out, pred, tdc, cal.time_resolution * cal.time_resolution);
steps.push_back({prop->out, upd.out, prop->F});
current = upd.out;

// The whole track with the deterministic annealing filter (daf.md)
track trk;
trk.hypothesis = hyp;
for (...) {                          // one site per wire plane, along the motion
  site s{w.z(), {}};
  s.candidates.push_back({w, tdc, +1, digit_index}); // both sides of the wire
  s.candidates.push_back({w, tdc, -1, digit_index});
  trk.sites.push_back(s);
}
state const seed = ...;              // from the track finder: parameters and covariance
auto const outcome = m_kf.fit(trk, seed);         // with the material of the engine, along the motion
if (!outcome.ok()) {
  // outcome.status, outcome.reason; trk.fit is empty
}
// trk.fit.states: smoothed state on each site; trk.fit.weights[k][i]: weight of candidate i of site k;
// trk.fit.chi2, trk.fit.ndf

// A track that stops in the tracker: the sites in reverse order, the seed on the last site along the motion
std::reverse(trk.sites.begin(), trk.sites.end());
state const end_seed = ...;          // on the last site along the motion, with its covariance
auto const back = m_kf.fit(trk, end_seed, fit_direction::against_motion);
// trk.fit.states.back(): the state on the first site the particle crosses
```

After the last plane, `smooth(steps)` gives the smoothed states (step 4). `fit()` does the loop, the update with
weights and the smoothing itself.

## Conversion to tracker::track

`kalman::track` is internal to the library ([Engine and session](#engine-and-session), paragraph "Track"). The persistent track is
`sand::tracker::track` (`include/tracker/track.h`), which holds plain types only and keys into the store of tracker
hits, `tracker_hits` (`include/tracker/hit.h`, one hit per digit, filled by the module
`sand::tracker::tracker_hit_builder`). The conversions are in the engine layer, header `track_conversion.hpp`.

One convention links the two: the `id` of a candidate is the position of its hit in the `tracker_hits` store, which is
also the position of its digit. A module that builds the sites from the store sets it, and gets the key of a hit
with `key()` of the store.

**To tracker::track.** `to_tracker_track()` always gives a track:

- with the outcome of a fit (`to_tracker_track(trk, outcome, fit_hypothesis, z_direction, dir, hits, calibration)`): with an ok
  outcome, the smoothed states with their covariance (lower triangle), chi2, ndf and, for each candidate, weight,
  residual, resolved drift radius and pull; with a failed one, its status and reason, and NaN in the fit quantities;
- without a fit (`to_tracker_track(trk, fit_hypothesis, z_direction, order, hits)`, for example from the track finder): sites
  and hits, status `not_fitted`, NaN in the fit quantities.

The sites are stored along the motion, whatever the direction of the fit: a fit against the motion stores its sites,
states, weights and residuals reversed, and the track records the direction of the fit. Each candidate is a
`hit_on_track`, both sides of a wire included, so that the stored track holds everything a refit needs. The side the
fit chose is the one with the larger weight. `z_direction` is the sign of p_z (the direction of the seed), which a
state needs and the sites alone do not give for a track of one site.

**Fit hypothesis.** A `sand::tracker::track` is a fit of the hits of one charged particle, not an identified particle.
The mass hypothesis is a condition of the fit, like the material model: it sets the energy loss, the multiple
scattering and the time of flight. The track stores it as `fit_hypothesis`, the PDG code of the mass hypothesis
**without sign** (13, 211, 321, 2212); the sign of the charge is the sign of q/p in the states. `to_tracker_track()`
stores the absolute value of the code it is given and rejects zero; `to_kalman_track()` rejects a stored code that is
not positive. `hypothesis_from_pdg()` uses only the mass and \|q\| of the code, so the code without sign gives the same
Kalman hypothesis as the signed one. Particle identification comes later, in another object.

**Hypothesis summaries.** The track also keeps a short summary of the fit with each mass hypothesis tried,
`track::hypotheses`, as input for the identification: one `hypothesis_fit` per hypothesis, with the positive PDG code,
the status and reason of that fit, its chi2 and ndf, and `qop` and `qop_sigma`, q/p and its standard deviation **at the
start of the track**. The start of the track is the first site along the motion, `sites.front()`: the momentum changes
along the track, so the hypotheses are compared at one common point (NaN if that fit failed). The momentum at the
production vertex will come from the vertex fit, not from the track.

- `to_tracker_track()` with an outcome fills one summary, the one of its own fit;
- `add_hypothesis_fit(tt, other_trk, other_outcome, code)` adds the summary of a fit of the same sites with another
  hypothesis, in either direction: q/p is taken from `states.front()` of a fit along the motion and from
  `states.back()` of a fit against it. It rejects a hypothesis already there and a fit of other sites;
- `find_hypothesis(code)` returns the summary of a hypothesis, or null;
- `validate()` checks the rules: positive and distinct codes; no summary of the own hypothesis for a track not fitted
  (which may have none at all); for a track with a fit, the summary of `fit_hypothesis` in step with the track (status,
  reason, chi2, ndf, and q/p and its standard deviation on `sites.front()`). The duplication is deliberate: every
  hypothesis is read the same way, and `validate()` keeps the two in step.

Nothing in the library chooses between the hypotheses: the module of the final fit and a later identification step
do.

**From tracker::track.** `to_kalman_track(trk, hits, geometry, particle_table, weights)` rebuilds the sites in the
order of the stored fit direction: the wires from `sand::geoinfo::tracker_info::wire_at()` of the channel of each hit,
the TDC from the hit, the hypothesis from `fit_hypothesis`; an overload takes a wire lookup and a hypothesis instead,
for tests without geometry. With `refit_weights::stored` the weights of the track become `track::initial_weights`
([Initial weights](daf.md#initial-weights)); with `refit_weights::configured` the refit uses the configured initial weights.
`to_kalman_state()` gives the smoothed state of a site, for example as the seed of a refit.

```cpp
#include <kalman/track_conversion.hpp>

auto const& hits = sand::tracker::tracker_hits_store();
auto const outcome = m_kf.fit(trk, seed, dir);
auto tt = to_tracker_track(trk, outcome, 13, seed.direction, dir, hits, m_kf.calibration());

// the same sites fitted as a proton: its summary next to the muon fit
kalman::track as_proton{hypothesis_from_pdg(instance<sand::particle_table>(), 2212), trk.sites, {}};
add_hypothesis_fit(tt, as_proton, m_kf.fit(as_proton, seed, dir), 2212);

// later, a refit from the stored track
auto again = to_kalman_track(tt, hits, instance<sand::geoinfo>().tracker(), instance<sand::particle_table>(),
                             refit_weights::stored);
auto const dir2 = to_kalman_direction(tt.direction);
auto const first = dir2 == fit_direction::along_motion ? 0 : tt.sites.size() - 1; // seed where the fit starts
auto const refit = m_kf.fit(again, to_kalman_state(tt, first), dir2);
```

The refit of a converted track with the seed, the direction and the settings of the first fit, and the configured
initial weights, gives the first fit bit for bit (tests `track_conversion` and `404_tracker_hits_write` /
`405_tracker_hits_read`). The conversion to `sand::reco::track` (`include/common/track.h`) waits for a consumer.

## Seeds

`sand::tracker::seed` (`include/tracker/seed.h`) is the contract between the seeders and the fit (see
`docs/tracker/pattern_recognition.md`, section "Seeds"): a state on a plane z, its covariance, its time window, the
keys of its hits, and a chi2 and ndf. The engine layer converts it and computes its quality, in
`track_conversion.hpp`:

- `to_kalman_state(seed)` gives the `kalman::state` that starts the fit (the same layout table as the tracks);
  `set_seed_state(seed, state)` writes a state into a seed;
- `seed_quality(seed, hits, wire_lookup, session)` (an overload takes `sand::geoinfo::tracker_info`) returns `{status,
  reason, chi2, ndf}`, the only source of the chi2 and ndf of a seed. Each hit is predicted with the measurement model
  of the DAF, `wire_time()` with the side the sign of the distance d (so the drift term is |d| / v_d: no left-right
  choice), on the state propagated to its wire by `session::propagate_in_field()` at beta = 1 (`s_seed_time_hypothesis`,
  the hypothesis of the time of a seed); chi2 is the sum of the squared TDC residuals over `time_resolution^2`, and ndf
  = hits - 6. The state is exact: no covariance, multiple scattering or energy loss. A seed with fewer than 7 hits is
  refused (`std::invalid_argument`), as are a hit twice and a state not finite. The failures that depend on the data are
  returned, not thrown, as for `daf_fit()`: `seed_quality_status` `propagation_failed` (the propagation to the plane of
  a wire fails, for example a state too steep for the propagator) or `residual_not_finite` (a TDC that is not finite);
  the result then has a reason naming the hit, chi2 NaN and ndf 0, and a seeder drops the seed. chi2 and ndf are valid
  only if `ok()`.

`session::propagate_in_field()` is the field-only propagation of a session whatever its material: a session of a
`"stations"` engine refuses a massless hypothesis in `propagate()` (energy loss), and a seed needs the time of flight
at beta = 1.

```cpp
#include <kalman/track_conversion.hpp>

seed sd;
set_seed_state(sd, fitted_state);
sd.hits = keys_of_the_hits; // sorted, each once
auto const q = seed_quality(sd, hits, instance<sand::geoinfo>().tracker(), m_kf);
if (!q.ok()) {
  UFW_DEBUG("{}", q.reason); // drop the seed
} else {
  sd.chi2 = q.chi2;
  sd.ndf  = q.ndf;
}
```

## Tracks from the truth

Until a track finder exists, the module `sand::tracker::tracker_ideal_tracks`
(`src/processes/tracker/ideal_tracks/`) is the way to fit tracks in a job: the "ideal pattern recognition", where the
hits of each track are assigned by the Monte Carlo truth, and the fit is the one of this library. It is the input of
the validation of the fit on simulated events ([Fits of truth-assigned tracks](validation.md#fits-of-truth-assigned-tracks)).

**Truth.** The library `sand_tracker_mc_truth` (`src/data/tracker/mc_truth/`, header `<mc_truth/mc_truth.hpp>`, its
[README](../../src/data/tracker/mc_truth/README.md)) gives, for an event or a spill, `make_event_truth()`. It is for
validation only: the reconstruction (seed, finder, final fit, vertex and their libraries) must not use it, directly or
through another library, and the ctest `mc_truth_boundary` enforces that (allow-list in
`tests/code_rules/check_mc_truth_boundary.py`). It gives:

- for each digit, its owner: the particle that set its TDC, the particle of its earliest signal (`drift_fast_digi`
  sets the TDC from the earliest arrival). A digit with signals of other particles is a shared digit: it belongs to its
  owner only, and the others are listed;
- for each charged particle that owns a digit: its digits ordered along its motion, by the true time of their deposit
  on the wire plane; its true state on the plane of each digit (position, slopes, \|p\|, q/p, time), from the deposit
  that set the TDC; its crossings of every wire plane; and how it ends, at rest in the tracker or not.

\|p\| comes from the trajectory points, interpolated on the chord nearest to the position. A particle that ends in a
hadronic inelastic interaction has \|p\| = 0 at its last point although it reached that point with its momentum: on
the last chord \|p\| is extrapolated from the previous one instead. The track ids are those of the edep-sim
trajectories, the ids of the spill in a spill. The library depends on the edep-sim reader, the geometry and the particle
table; the Kalman library does not depend on it, nor it on the Kalman library.

**Tracks.** For each charged particle with at least `min_hits` digits the module makes one `sand::tracker::track`:

- consecutive digits of the particle on the same wire plane are the candidates of one site, both sides of each wire.
  The fit needs sites strictly monotonic in z, so the track stops where the particle turns back in z (a loop or a
  backscatter): the digits after the turn are not on the track;
- the direction of the fit follows the rule of [Engine and session](#engine-and-session), with the truth: against the
  motion if the particle stops in the tracker (it ends at rest, not in an inelastic interaction nor in a decay in
  flight, anywhere inside the tracker envelope, targets and frames included), along it otherwise (key `direction`,
  `"truth_rule"` in the reference); `"along"` or `"against"` force a direction;
- the seed is on the first site of the fit order: the true state on its plane, smeared with independent Gaussian
  deviates (key `seed_smearing`: 1 mm, 0.01, 10% of \|q/p\| and 2 ns in the reference configuration, as in the studies),
  with the squares of the same standard deviations on the diagonal of its covariance. The deviates come from the random
  engine of the framework, `ufw::process::random_engine()` (one `std::mt19937_64` for the job, seeded once by the
  `"seed"` key of `"contexts"` and shared by the modules), six per track in the order of the tracks: for the same digits
  the module gives the same tracks. With `drift_fast_digi`, which orders the wires by DAQ channel, the whole job is
  reproducible bit for bit with a fixed seed
  ([Fits of truth-assigned tracks](validation.md#fits-of-truth-assigned-tracks));
- the hypotheses are the key `hypotheses`, or, when it is empty (`[]`, the reference), the hypothesis of the true
  particle, its PDG code without sign. Before issue 193 this was the meaning of the absent key; the key is now
  required. The first hypothesis is fitted in full, the others become hypothesis summaries (`add_hypothesis_fit()`);
- the tracks of electrons and positrons are not fitted, since the library rejects them until issue
  [174](https://baltig.infn.it/dune/sandreco/-/issues/174): status `not_fitted` and a reason that says so, counted in
  the log. A hypothesis 11 in `hypotheses` is a configuration error.

The output has one track per particle that passes the cut, fitted or not, in increasing track id. A track does not
record its particle: the owner of its hits gives it back, and the module `tracker_validation` compares the tracks with
the truth ([Tracker: validation against the Monte Carlo truth](../tracker/validation.md)). The requirements are in the
Doxygen block of the module and every key is required: the values, units and justifications are in the reference
configuration `config/tracker/tracker_ideal_tracks.json` ([Configuration of the chain](../tracker/configuration.md)):

<!-- reference table: tracker_ideal_tracks -->
| Key | Value | Unit | Justification |
|---|---|---|---|
| `min_hits` | 10 | digits | Hand-chosen, issue 180: the value of the studies of the ideal tracks (docs/kalman/validation.md, section Fits of truth-assigned tracks), equal to the cut of a reconstructable particle of the validation (reconstructable.min_hits of tracker_validation). |
| `seed_smearing.position` | 1.0 | mm | Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections Fit direction and Fits of truth-assigned tracks). |
| `seed_smearing.slope` | 0.01 | - | Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections Fit direction and Fits of truth-assigned tracks). |
| `seed_smearing.qop_relative` | 0.1 | - | Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections Fit direction and Fits of truth-assigned tracks), 10% of \|q/p\|. |
| `seed_smearing.time` | 2.0 | ns | Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections Fit direction and Fits of truth-assigned tracks). |
| `hypotheses` | [] | - | Empty: fit with the hypothesis of the true particle, its PDG code without sign (issue 180): the ideal tracks measure the fit, not the particle identification. Before issue 193 this was the meaning of the absent key; the key is now required, and [] asks for the true particle. |
| `direction` | "truth_rule" | - | The rule of docs/kalman/usage.md, section Engine and session, with the truth in place of a reconstructed test: against the motion if the true particle stops in the tracker, along it otherwise. |
<!-- end of reference table -->

The framework test `406_tracker_ideal_tracks` runs it after the digitization and `tracker_hit_builder`.

## Public interface and namespace detail

Everything in `sand::tracker::kalman` is the public interface, used by the reconstruction modules.

The nested namespace `sand::tracker::kalman::detail` holds helpers that are not part of that interface:

- `detail::derivatives()`: right-hand side of the equations of motion and its Jacobian, used by `propagate()`;
- `detail::wire_distance()`: distance of closest approach and position along the wire, used by `wire_time()`;
- `detail::symmetrize()`: symmetric part (C + C^T) / 2 of a general matrix, used by `update()` and `smooth()` to store
  the new covariance ([Gain K and update](measurement_update.md#gain-k-and-update)).

Modules should not call them. They are declared in the headers, rather than hidden in the `.cpp` files, only because
the standalone tests check them directly against analytic results, finite differences and exact expectations.
