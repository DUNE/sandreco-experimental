# Tracker: configuration of the chain

The modules of the tracker chain have no configuration defaults in the code. Every setting comes from the job
configuration, and a missing key is an error. The reference value of each key, its unit and the reason for that value
are written once, in the Configuration section of the Doxygen block of the module.

## The convention

- **Every key is required.** A module (or global) reads every key it uses from its block of the job configuration,
  with no fallback value. A missing key, a value of the wrong type or a value out of its range stops the job at
  configuration. The modules and the globals read every key with the strict reader of
  `include/common/utils/settings_reader.h`, one line per key, straight into the settings struct of the library that
  uses it. A missing key, a value of the wrong type or out of its range throws a `std::invalid_argument` whose message
  names the module or the global (the owner) and the full key, dotted for a key of a group:

  ```
  sand::tracker::spill_slicer: missing required key 'margin'.
  sand::tracker::seeding::seed_builder: missing required key 'points.max_chi2'.
  sand::tracker::seeding::seed_builder: 'covariance.sigma_x' must be a finite number > 0, got 0.
  sand::tracker::spill_slicer: 'min_hits' must be an integer in [1, 18446744073709551615], got 0.
  ```

  The reader converts nothing: an integer key rejects 2.7, `true` and, for a count, a negative value, rather than
  truncating or wrapping them; a number key accepts an integer (25 is the number 25).

- **The Doxygen table is the only place of the reference values.** The Configuration section of each module (and of
  the global of the seeds) has two tables: the keys, with their type, unit, range and meaning, and the reference
  values, each with its justification (a chi2 quantile, a geometric scale, a measurement with its issue, or
  "hand-chosen, to be tuned"). A long justification is a short phrase in the table and a numbered note below it. The
  documentation pages point to these tables and do not copy the values.
- **The tests carry the values of their scenarios.** The job files of `tests/framework` and the configurations of the
  standalone tests hold the values that their scenario needs. They may differ from the reference values, and nothing
  checks that they match.
- **No unknown-key check.** A key that the module does not read is ignored: a misspelt key surfaces as the missing
  key that it was meant to be, but a stale key left in a job (one that a module no longer reads) is not reported.
- **Settings and constants.** A setting is a configuration key. The literals left in the code are mathematics
  (sqrt(12), midpoints, the three points of a triplet), rounding tolerances with their reason next to them (such as
  the collinearity test of the circle of a triplet) and choices that belong to a later step (the pion hypothesis of
  the track finder, `tracker_track_finder::s_fit_hypothesis`).
- **Settings start not set.** The members of the settings structs and of the modules have no default value either:
  a floating member starts at quiet NaN, an integer member at a named sentinel below its range (`s_unset_int`, -1,
  or `s_unset_count`, 0), an enumeration at a named value outside its enumerators (such as
  `tracker_track_finder::s_unset_direction`), an output path empty. A boolean has no initializer. A list that is
  valid when empty (`hypotheses` of `tracker_ideal_tracks`: the true particle) has no sentinel; its key is required.
- **Checks once, at configuration.** Each settings struct has one owner that fills it from the job configuration: the
  seed builder in its constructor, the modules in `configure()`. The owner checks the type of each key as it reads it,
  then the ranges and the consistency of the settings once, after reading all the keys. A key forgotten in the reading
  code leaves its member not set, and these checks reject it. The functions of the libraries (`build_triplet_seeds()`,
  `find_tracks()`, `road_daf()` and the others) do not check their settings again: they require settings that pass the
  checks of their owner. Where the checks of a struct are written in a `check()` function (`seeding::triplets::check()`,
  `finding::check()`, `validation::check()`, `tracker_track_finder::check()`), only its owner calls it.
- **Checks that NaN fails.** A range check is written so that NaN fails it: `!(x > 0.)` rather than `x <= 0.`, or
  `std::isfinite(x)` first. The helpers of `include/common/utils/settings_checks.h` (`sand::utils::number`,
  `integer`, `first`) are written so, and the sentinels `s_nan`, `s_unset_int` and `s_unset_count` are defined there.
  The libraries use only this header, which reads no JSON; `settings_reader.h` is for the owners that read the job
  configuration.
- **One reader, checks by owner.** The type of each key is checked by the reader; the ranges and the consistency are
  checked by the `check()` of the struct, called by its owner, which adds its name with `sand::utils::check()`. The rule
  "one line per key, straight into the struct" is checked in review, not by a test.

The same convention holds for the Kalman engine, `sand::tracker::kalman::engine` (`daf_config` and the other blocks
of `docs/kalman/usage.md`): its structs `reco_calibration`, `propagator_config` and `daf_config` start at NaN or a
sentinel, and `check()` of each struct is called by the engine only. `propagate()` and `daf_fit()` do not check their
settings: valid settings are a precondition of their contracts. The engine keeps its own unknown-key check, which
also throws `std::invalid_argument`.

## Where the reference values are

The Configuration section of the Doxygen block of each module, in the `run` section of a job:

- `sand::tracker::spill_slicer`: `src/processes/tracker/spill_slicer/spill_slicer.cpp`;
- `sand::tracker::seed_finder`, which has no key:
  `src/processes/tracker/seed_finder/seed_finder.cpp`;
- `sand::tracker::tracker_track_finder`:
  `src/processes/tracker/track_finder/tracker_track_finder.cpp`;
- `sand::tracker::tracker_ideal_tracks`:
  `src/processes/tracker/validation/ideal_tracks/tracker_ideal_tracks.cpp`;
- `sand::tracker::tracker_validation`:
  `src/processes/tracker/validation/track_validation/tracker_validation.cpp`;
- `sand::tracker::seed_validation`:
  `src/processes/tracker/validation/seed_validation/seed_validation.cpp`.

The globals, in the `globals` section of a job:

- the global of the seeds, `sand::tracker::seeding::seed_builder`: `src/data/tracker/seeding/seed_builder.hpp`;
- the global of the validation, `sand::tracker::validation::truth_comparison`, whose one key `min_purity` is shared by
  the track and the seed validation: `src/data/tracker/validation/truth_comparison.hpp`.

One reference value changes how a key is written in a job rather than what it does: `hypotheses` of
`tracker_ideal_tracks` is `[]`, which means "fit with the hypothesis of the true particle". Before issue 193 this was
the meaning of the absent key; the key is now required.

The reference values are the former defaults of the code, unchanged. With them, the chain gives the same seeds, tracks
and validation summaries, bit for bit, as before the defaults were removed (issue 193).

## How a job sets them

ufw cannot include or extend a configuration file. A job is one JSON file, and its top-level keys are `ufw`
(`ufw-loglevel`, `ufw-basepath`, `ufw-ldpath`, `ufw-ignore-errors`, `ufw-env`), `globals`, `contexts` and `run`:
nothing merges another file into it. A job therefore carries the complete block of each module: every key of the
table of the module, with the reference value or the value of its own scenario. For example, the block of the spill
slicer in the framework test 510:

```json
"run" : [
  {
    "sand::tracker::spill_slicer" : { "margin" : 10.0, "min_hits" : 1 },
    "reqs" : { "hits" : "tracker_hits_store" },
    "prods" : { "timeranges" : "tracker_timeranges" }
  }
]
```

The framework tests of the chain (506, 509 to 514) carry complete blocks; some of their values are those of their
scenario (the labels and the output files of the validations, `min_hits` 5 of `tracker_ideal_tracks` in 506 and 509,
the `reconstructable` cut of the validations of 509 and 514).

## The global of the seeds

The seeds are built by the global complex data `sand::tracker::seeding::seed_builder` (library `sand_tracker_seeding`,
`src/data/tracker/seeding/`), configured once in `globals`:

```json
"globals" : {
  "sand::tracker::seeding::seed_builder" : { "points" : { "max_chi2" : 9.0, "min_crossing" : 0.05 }, "..." : "..." }
}
```

Its constructor reads the settings (`seeding::triplets::triplet_settings`) and gets the tracker and the field from
`sand::geoinfo`, so a job needs `sand::geoinfo` with a field in `globals`. Its one function, `build()`, is const: it
builds the seeds of a window from the given hits with the caller's Kalman session and returns the seeds and the
count of the seeds of that call dropped by `seed_quality()`. It has no mutable state, so several threads may share it.

Two modules use it:

- `sand::tracker::seed_finder` builds the seeds of every window. It has no settings of its own.
- `sand::tracker::tracker_track_finder` builds new seeds on the free hits of a window when it reseeds, with the same
  settings: the reseeding builds the seeds that the seed finder would build on the same hits.

Both get the global in their `configure()`, so that an error in its configuration stops the job at configuration,
like the errors of the modules, rather than in the first event.

**A job with the seed finder or the track finder must list `"sand::tracker::seeding::seed_builder"` in `globals`**, with
every key of the table of its Doxygen block (`src/data/tracker/seeding/seed_builder.hpp`). ufw
builds a global from its block in `globals` and has no defaults for it: without the block, the `configure()` of the
first of the two modules fails, and ufw prints the message of its JSON library, with the name of the task and of the
missing key, then the job aborts:

```
[error] [runner.cpp:136] Caught exception during configuration of task sand::tracker::seed_finder:
  [json.exception.out_of_range.403] key 'sand::tracker::seeding::seed_builder' not found
terminate called after throwing an instance of 'ufw::exception'
```

(one line in the log, cut here; with the track finder the task is `sand::tracker::tracker_track_finder`). This message
comes from ufw, not from the global, so it does not follow the form of the messages above. An empty block (`{}`)
reaches the global and fails on its first missing key, `points.max_chi2`. The validation of the seeds
(`sand::tracker::seed_validation`) reads no setting of the seed building.

## Errors shown by ufw

ufw adds the name of the task to an exception thrown by `configure()`, then the job aborts. A missing key:

```
[error] [settings_reader.h:69] sand::tracker::spill_slicer: missing required key 'margin'.
[error] [runner.cpp:136] Caught exception during configuration of task sand::tracker::spill_slicer:
  sand::tracker::spill_slicer: missing required key 'margin'.
terminate called after throwing an instance of 'ufw::exception'
```

(the second line is one line in the log, cut here)

A global is built at its first use. Built in the `configure()` of a module, its errors follow the same path. Built in
an event, ufw adds no name: it logs the exception and the context, and the job stops on the exception limit:

```
[error] [settings_reader.h:249] sand::tracker::seeding::seed_builder: 'points.max_chi2' must be a finite number > 0,
  got -1.
[warning] [runner.cpp:244] Caught exception 'std::invalid_argument' in context 0: '...'
[error] [runner.cpp:249] Exception limit exceeded (1 out of 0 allowed)
```

The messages of the modules and of the global therefore always start with their type.

## Tests

The configuration tests of each module (`tracker_spill_slicer_config`, `tracker_seed_builder_config`,
`tracker_track_finder_config`, `tracker_ideal_tracks_config`, `tracker_seed_validation_config`, `tracker_validation`)
configure it with the values of their own scenario and check, for each key, a missing key, a value of the wrong type
and a value out of its range (the values read are checked too, except by `tracker_track_finder_config`: the module
keeps them private): each case checks that the exception is `std::invalid_argument`
and that its message names the key. They also check the consistency checks of the module (for example `min_wires` 6
rejected). The fit service has the same tests in `kalman_engine`, and the seed builder and the fit service each have a
test of the missing field (`tracker_seed_builder_no_field`, `kalman_engine_no_field`). The reader and the checks have
their own tests, `settings_reader` and `settings_checks`. The configuration tests of the
seed builder and of the track finder, and `tracker_validation` for the cuts of a reconstructable particle, also check
that settings not set fail the `check()` that their owner calls. No test checks that every key is required, nor that
the tests use the reference values.

## Modules outside the chain

The convention covers the tracker chain: the spill slicer, the global of the seeds and the seed finder, the track
finder, `tracker_ideal_tracks`, `tracker_validation`, the seed validation and the settings structures they use. The
tracker hit builder and the clustering have no settings, and the drift digitization already requires its keys. Other
modules still have defaults in the code (`cfg.value(key, default)`) and keep them for now: the fast reconstruction
(`src/processes/fast`), the GRAIN modules (spill slicer, optical simulation, volume reconstruction, voxels to point
cloud, Hough transform, cluster fit), the ECAL modules (spill slicer, cell pair builder, reco cell builder,
preclustering), the common smearing modules and `truth_filler`, and the drift configuration of `sand::geoinfo`.
