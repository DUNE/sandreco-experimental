# Tracker: configuration of the chain

The modules of the tracker chain have no configuration defaults in the code. Every setting comes from the job
configuration, and a missing key is an error. The value of each key, its unit and the reason for that value are
written once, in a reference configuration per module.

## The convention

- **Every key is required.** A module (or global) reads every key it uses from its block of the job configuration.
  A missing key, a value of the wrong type or a value out of its range stops the job at configuration. The error is a
  `std::invalid_argument` whose message names the module and the key (dotted for a key of a group):

  ```
  sand::tracker::spill_slicer: missing required key 'min_hits'.
  sand::tracker::seeding::seed_builder: 'covariance.sigma_x' must be a finite number > 0, got 0.0.
  ```

- **No unknown-key check.** A key that the module does not read is ignored: a misspelt key surfaces as the missing
  key that it was meant to be, but a stale key left in a job (one that a module no longer reads) is not reported.
- **Settings and constants.** A setting is a configuration key. The literals left in the code are mathematics
  (sqrt(12), midpoints, the three points of a triplet), rounding tolerances with their reason next to them (such as
  `seeding::station_layout::s_same_direction`, the angle under which two wires are parallel) and choices that belong
  to a later step (the pion hypothesis of the track finder, `tracker_track_finder::s_fit_hypothesis`).
- **Checks by hand.** Each module reads its keys itself and writes its range checks with `UFW_EXCEPT`. There is no
  common configuration-reading layer.

The same convention holds for the Kalman engine, `sand::tracker::kalman::engine` (`daf_config` and the other blocks
of `docs/kalman/usage.md`). The engine keeps its own unknown-key check.

## The reference configurations

The references live in `config/tracker/`, one file per module and one for the global of the seeds:

| File | Type | Section of the job |
|---|---|---|
| `spill_slicer.json` | `sand::tracker::spill_slicer` | `run` |
| `seed_builder.json` | `sand::tracker::seeding::seed_builder` | `globals` |
| `seed_finder.json` | `sand::tracker::seed_finder` (no key) | `run` |
| `tracker_track_finder.json` | `sand::tracker::tracker_track_finder` | `run` |
| `tracker_ideal_tracks.json` | `sand::tracker::tracker_ideal_tracks` | `run` |
| `tracker_validation.json` | `sand::tracker::tracker_validation` | `run` |
| `seed_validation.json` | `sand::tracker::seed_validation` | `run` |

One reference value changes how a key is written in a job rather than what it does: `hypotheses` of
`tracker_ideal_tracks` is `[]`, which means "fit with the hypothesis of the true particle". Before issue 193 this was
the meaning of the absent key; the key is now required.

A reference is JSON, so that the tests and the tools read it with the JSON library that every part of sandreco
already uses. JSON has no comments, so the justification is a member of each key, next to its value:

```json
{
  "type" : "sand::tracker::spill_slicer",
  "section" : "run",
  "keys" : {
    "margin" : {
      "value" : 10.0,
      "unit" : "ns",
      "justification" : [
        "Measured, issue 188: the largest gap between the hits of a reconstructable particle is at most 3.1 ns over",
        "..."
      ]
    },
    "min_hits" : { "value" : 1, "unit" : "hits", "justification" : [ "..." ] }
  }
}
```

- `type`: the type of the module or of the global, as written in a job.
- `section`: `run` for a module, `globals` for a global.
- `keys`: the keys. An object with a member `value` is a key, any other object a group of keys. A key has exactly
  `value`, `unit` (`""` for a number without unit, a boolean or a name) and `justification`. The justification is an
  array of lines, so that the files stay within 120 columns (JSON has no line continuation).

The justification is written only here. The Doxygen block of each module gives the type and the range of each key
and points to its reference. The tables of the documentation pages are generated from the references (below).

The values of the references are the former defaults of the code, unchanged. With them, the chain gives the same
seeds, tracks and validation summaries, bit for bit, as before the defaults were removed (issue 193).

### The tool

`tools/config/reference_config.py` reads the references:

```
tools/config/reference_config.py check config/tracker/*.json     # the form and the canonical layout
tools/config/reference_config.py format config/tracker/*.json    # rewrite in the canonical layout
tools/config/reference_config.py values config/tracker/seed_builder.json   # the block of a job
tools/config/reference_config.py table config/tracker/seed_builder.json    # a Markdown table
tools/config/reference_config.py docs docs/tracker/*.md docs/kalman/usage.md   # rewrite the generated tables
```

A generated table of a page sits between the lines `<!-- reference table: <name> -->` and
`<!-- end of reference table -->`. After a change of a reference, run `format` on it and `docs` on the pages. The
pages with tables are those of `docs/tracker` and `docs/kalman/usage.md` (the table of `tracker_ideal_tracks`).

## How a job uses them

ufw cannot include or extend a configuration file. A job is one JSON file, and its top-level keys are `ufw`
(`ufw-loglevel`, `ufw-basepath`, `ufw-ldpath`, `ufw-ignore-errors`, `ufw-env`), `globals`, `contexts` and `run`:
nothing merges another file into it. A job therefore carries complete blocks. Take the block of a module with
`reference_config.py values`, and change in it only what the job needs (a label, the output files, a study value):

```json
"run" : [
  {
    "sand::tracker::spill_slicer" : { "margin" : 10.0, "min_hits" : 1 },
    "reqs" : { "hits" : "tracker_hits_store" },
    "prods" : { "timeranges" : "tracker_timeranges" }
  }
]
```

The framework tests of the chain (406, 409 to 414) carry complete blocks, with the reference values except where a
test needs its own (the labels and the output files of the validations, `min_hits` 5 of `tracker_ideal_tracks` in 406
and 409, the `reconstructable` cut of the validations of 409 and 414).

## The global of the seeds

The seeds are built by the global complex data `sand::tracker::seeding::seed_builder` (library `sand_tracker_seeding`,
`src/data/tracker/seeding/`), configured once in `globals`:

```json
"globals" : {
  "sand::tracker::seeding::seed_builder" : { "points" : { "max_chi2" : 9.0, "min_crossing" : 0.05 }, "..." : "..." }
}
```

Its constructor reads the settings (`seeding::pipeline_settings`) and builds the stations of the tracker in z order
from `sand::geoinfo` (`seeding::station_layout`), so a job needs `sand::geoinfo` with a field in `globals`. Its one
function, `build()`, is const: it builds the seeds of a window from the given hits with the caller's Kalman session and
returns the seeds and the counters of that call. It has no mutable state, so several threads may share it.

Two modules use it:

- `sand::tracker::seed_finder` builds the seeds of every window. It has no settings of its own (its reference has no
  key).
- `sand::tracker::tracker_track_finder` builds new seeds on the free hits of a window when it reseeds, with the same
  settings: the reseeding builds the seeds that the seed finder would build on the same hits.

Both get the global in their `configure()`, so that an error in its configuration stops the job at configuration,
like the errors of the modules, rather than in the first event.

**A job with the seed finder or the track finder must list `"sand::tracker::seeding::seed_builder"` in `globals`**,
with every key of its reference, `config/tracker/seed_builder.json` (`reference_config.py values` prints the block;
the values, units and justifications are in the table of
[Pattern recognition](pattern_recognition.md), section "Seeds"). ufw builds a global from its block in `globals` and
has no defaults for it: without the block, the `configure()` of the first of the two modules fails, and ufw prints
the message of its JSON library, with the name of the task and of the missing key, then the job aborts:

```
[error] [runner.cpp:136] Caught exception during configuration of task sand::tracker::seed_finder:
  [json.exception.out_of_range.403] key 'sand::tracker::seeding::seed_builder' not found
terminate called after throwing an instance of 'ufw::exception'
```

(one line in the log, cut here; with the track finder the task is `sand::tracker::tracker_track_finder`). This message
comes from ufw, not from the global, so it does not follow the form of the messages above. An empty block (`{}`)
reaches the global and fails on its first missing key, `points.max_chi2`. The validation of the seeds
(`sand::tracker::seed_validation`) reads no setting of the seed building: it shares with it only the tolerance under
which two wires are parallel (`seeding::station_layout::s_same_direction`).

## Errors shown by ufw

ufw adds the name of the task to an exception thrown by `configure()`, then the job aborts:

```
[error] [spill_slicer.cpp:86] sand::tracker::spill_slicer: missing required key 'margin'.
[error] [runner.cpp:136] Caught exception during configuration of task sand::tracker::spill_slicer:
  sand::tracker::spill_slicer: missing required key 'margin'.
terminate called after throwing an instance of 'ufw::exception'
```

(the second line is one line in the log, cut here)

A global is built at its first use. Built in the `configure()` of a module, its errors follow the same path. Built in
an event, ufw adds no name: it logs the exception and the context, and the job stops on the exception limit:

```
[error] [seed_builder.cpp:51] sand::tracker::seeding::seed_builder: 'points.max_chi2' must be a finite number > 0,
  got -1.0.
[warning] [runner.cpp:244] Caught exception 'std::invalid_argument' in context 0: '...'
[error] [runner.cpp:249] Exception limit exceeded (1 out of 0 allowed)
```

The messages of the modules and of the global therefore always start with their type.

## Tests

- `tracker_reference_configurations` (standalone, `tests/standalone/reference_config`): for every reference, its
  form; its values configure the module (or build the global); without any one of its keys the module stops with a
  message that names it and the key; a value of the wrong type for any key, and out-of-range values of the keys that
  have a range, are rejected naming the key. Each reference has therefore exactly the keys its module reads.
- `reference_configurations_form` and `reference_configurations_docs` (`tests/code_rules`): `reference_config.py
  check` on every reference, and `reference_config.py docs --check` on the pages of `docs/tracker` and on
  `docs/kalman/usage.md`.
- The configuration tests of each module (`tracker_spill_slicer_config`, `tracker_seed_builder_config`,
  `tracker_track_finder_config`, `tracker_validation`): the values read from the reference, other values, missing
  keys and the limits of the ranges.

## Modules outside the chain

The convention covers the tracker chain: the spill slicer, the global of the seeds and the seed finder, the track
finder, `tracker_ideal_tracks`, `tracker_validation`, the seed validation and the settings structures they use. The
tracker hit builder and the clustering have no settings, and the drift digitization already requires its keys. Other
modules still have defaults in the code (`cfg.value(key, default)`) and keep them for now: the fast reconstruction
(`src/processes/fast`), the GRAIN modules (spill slicer, optical simulation, volume reconstruction, voxels to point
cloud, Hough transform, cluster fit), the ECAL modules (spill slicer, cell pair builder, reco cell builder,
preclustering), the common smearing modules and `truth_filler`, and the drift configuration of `sand::geoinfo`.
