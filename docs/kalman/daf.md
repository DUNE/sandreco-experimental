# Kalman filter: deterministic annealing filter

`daf_fit()` fits a track when the assignment of the measurements is ambiguous: the two sides of each
wire, and other digits on the same plane. It is the deterministic annealing filter (DAF) of reference [5]: the filter
and smoother of [Gain K and update](measurement_update.md#gain-k-and-update) and [Smoother](measurement_update.md#smoother), iterated with weights on the competing measurements. The weights are annealed
from a high temperature down to T = 1, and the measurement variance is annealed with them. `session::fit()` calls it
with the probe and the settings of the session ([Engine and session](usage.md#engine-and-session)).

**The seed must give the track time to a few ns.** The time is a parameter of the fit. While the sides are not known,
it is nearly degenerate with the drift distances: see [Seed requirements](#seed-requirements).

The [fit flow diagram](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_fit.md) (Mermaid, rendered
by GitLab only) shows the steps of `daf_fit()` in the order of the code: checks, initial weights, one filter and
smoother per temperature, the passes at T = 1 until the weights converge, the final pass and the `daf_status` of the
outcome.

## Track, sites and candidates

Header `track.hpp`. The fit works on a `kalman::track` ([Engine and session](usage.md#engine-and-session)). Its input is
the particle hypothesis and a list of `site`s, ordered along the motion of the particle (z increasing for
`direction = +1`, decreasing for `direction = -1`) or, for a fit against the motion, in the reverse order: see
[Fit direction](#fit-direction). A site is a wire plane (`z`) with its `measurement_candidate`s.
Each candidate is a wire, a measured TDC time and a side (+1 or -1), plus an opaque `id` that the fit does not use
(for example the index of the digit). A wire digit gives two candidates, one per side. Other digits on the same plane
are more candidates. The wires of a site must lie on its plane: a precondition that the fit does not check, guaranteed by
the planes of `sand::geoinfo` from which the reconstruction modules build the sites. Building the sites, the track finder
and the competition of several tracks for the same digits are outside the library.

The particle hypothesis is the one of the track (`track::hypothesis`). It enters every propagation of the fit: time of
flight, energy loss and multiple scattering ([Propagator f](propagation.md#propagator-f) and [Material effects](propagation.md#material-effects)).

## Weights

With V = sigma_t^2 (`time_resolution`, [Measurement noise V](measurement_update.md#measurement-noise-v)) and r_i the residual of `wire_time` for candidate i
on the smoothed state of the previous pass:

```
chi2_i = r_i^2 / (T V)
phi_i  = exp(-chi2_i / 2)
w_i    = phi_i / (sum_j phi_j + exp(-chi2_cut / (2T)))
```

The sum runs over the candidates of the same site. The cutoff term is the weight left to "none of them": a single
candidate at r^2 / V = chi2_cut gets weight 1/2 at any temperature. `daf_weights()` computes the weights with a common
scale factor, so that candidates far above the cutoff get weight 0 instead of 0 / 0. A non-finite chi2 gets weight 0.

## Passes

One pass for each temperature T of the schedule (`temperatures`):

1. weights at T from the smoothed states of the previous pass. The first pass uses the initial weights (see below);
2. filter: propagate site by site in the order of the sites, with the material. At each site, update with every candidate whose weight
   is above `min_weight`, one after the other, with `update(..., weight)` and variance T V, that is T V / w ([Gain K and update](measurement_update.md#gain-k-and-update)). With `anneal_variance = false` the variance is V / w at every temperature; the weights are the same;
3. Rauch-Tung-Striebel smoother over the pass ([Smoother](measurement_update.md#smoother)).

After the schedule, passes at T = 1 are repeated until the weights computed from the last pass differ from those it
used by no more than `convergence_threshold`, or `max_iterations` extra passes are done. `converged` says which.

## Schedule

The schedule of the tests and of the example configuration is {81, 81, 9, 4, 1, 1}. The first
temperature is repeated: the first pass uses the initial weights, not weights computed at 81 from a track. Without the
second pass at 81 the toy loses 0.5-2% of left-right efficiency with a 1 mm, 2 ns seed, and 17-30% with a 5 mm, 10 ns
seed ([toy results](validation.md#deterministic-annealing-filter-on-toy-tracks)). With the variance annealed, the first passes are soft
fits through the wire positions: sigma = 9 x 3.5 ns at T = 81, about 1.6 mm in drift distance. The following
temperatures sharpen them. Without the variance annealing the first pass forces the track onto the wires (see
[Seed requirements](#seed-requirements)).

## Initial weights

`initial_weights`:

- `equal` gives 1/n to the n candidates of each site. Every site starts with the information of one measurement: 0.5
  and 0.5 for the two sides of a wire;
- `prediction` propagates the seed to each site without updates and computes the weights at the first temperature
  with r_i^2 / (T V + H C H^T), C the covariance of the prediction. Sites far from the seed get nearly equal weights.

In the toy, `prediction` gives the same left-right efficiency as `equal` with a 5 mm, 10 ns seed, and 2-2.6% less
with a 1 mm, 2 ns seed ([toy results](validation.md#deterministic-annealing-filter-on-toy-tracks)). The tests use `equal`.

A track can also bring its own weights for the first pass, `track::initial_weights` (one per candidate, each in [0, 1]):
when not empty they replace the configured choice for that track only. The track finder uses them to refit the hits it
keeps from the weights of its first fit (`prune_and_refit()`). Weights that do not match the candidates of the
track, in number or range, make the input invalid.

## Final pass

Then one more filter and smoother at T = 1, with the converged weights fixed and the
covariance of the seed multiplied by `final_prior_scale` (10^4 in the tests). The states, residuals, chi2 and ndf of
the result come from this pass. The reason: in the reconstruction the track finder builds the seed from the same
digits that the fit uses, so the seed is not an independent measurement. Keeping its covariance would count those
digits twice. The covariance of the result would be too small, and chi2/ndf would be above 1: about
sum w / (sum w - 6), 1.23-1.25 in the toy ([toy results](validation.md#deterministic-annealing-filter-on-toy-tracks)). Inflating it keeps the seed only as the starting point of the linearisation,
which in the final pass is the converged track anyway, and chi2 has mean ndf. With `final_prior_scale = 1` there is
no final pass. The result is the last pass of the annealing, with the seed counted as a measurement. Use it when the
seed is independent of the digits, for example a vertex or a track from another detector.

## Result

`daf_result`, the member `fit` of the track. Its vectors follow the order of the sites as given to the fit, whatever
the direction, and `direction` records the direction of the fit ([Fit direction](#fit-direction)). It holds the
smoothed state on each site, the weight of each
candidate (`weights[site][candidate]`) and its residual on the smoothed state (`residuals[site][candidate]`, in ns),
the sites skipped in the last pass, the number of passes (final pass included), the convergence flag, and:

```
chi2          = sum_i w_i r_i^2 / (V + H C H^T)     candidates used in the final pass (or the last pass)
ndf           = sum_i w_i - 6                       all the weights minus the six track parameters
smoothed_chi2 = sum_i w_i r_i^2 / V                 smoothed residuals
```

In chi2, r_i and C are the residual and the covariance before the update of that candidate, and V is not scaled by
the temperature. smoothed_chi2 is smaller, about 0.8 ndf: the smoothed track follows part of the scattering. The
values of chi2/ndf in the toy are in the [toy results](validation.md#deterministic-annealing-filter-on-toy-tracks).

## Outcome

`daf_fit()` and `session::fit()` return a `daf_outcome`: a `daf_status` and a `reason`, which gives the
pass and the site. Failures do not throw. The result is valid only if the outcome is `ok()`; after a failure
`track::fit` is empty.

The settings are not checked here: they must pass `check()` of each struct (`daf_config`, `reco_calibration`,
`propagator_config`), which their owner, the engine, runs on its configuration (precondition of `daf_fit()`). There
is therefore no status for invalid settings; the value `invalid_config` of `sand::tracker::track::fit_status` stays in
the file format and is not produced.

| `status` | When |
|----------|------|
| `ok` | the fit succeeded |
| `invalid_input` | a particle hypothesis with \|q\| <= 0 or a negative mass, a seed direction other than ±1, a fit direction other than the two values, no sites, a site without candidates, a side other than ±1, sites not strictly monotonic in z in the order that the fit direction and the seed direction require ([Fit direction](#fit-direction)), initial weights of the track (`track::initial_weights`) not one per candidate or not in [0, 1] |
| `propagation_failed` | a propagation failed (track too steep; along the motion, particle stopped in the material), in a pass or when propagating the seed for the initial weights |
| `not_positive_definite` | the seed, a filtered or a smoothed covariance is not positive definite, or the smoother could not invert a predicted covariance |
| `no_measurements` | in a pass every candidate of every site was below `min_weight` |

An unbound field probe throws, as in `propagate()`.

## Settings

`daf_config`, from the `"daf"` key of the engine ([Configuration](usage.md#configuration)). It has no default values. `check()`
returns the first problem found, or nothing:

| Member | Meaning | Valid values |
|--------|---------|--------------|
| `temperatures` | annealing schedule, one pass per temperature | not empty, all positive |
| `chi2_cut` | cutoff chi2 (9: 3 sigma) | positive |
| `max_iterations` | maximum number of extra passes at T = 1 | not negative |
| `convergence_threshold` | converged when no weight changes by more than this | positive |
| `min_weight` | candidates with a weight not above this are left out of the update | [0, 1) |
| `anneal_variance` | update with variance T V / w; false: V / w | |
| `initial_weights` | weights of the first pass: `equal` or `prediction` | |
| `final_prior_scale` | factor on the seed covariance in the final pass; 1: no final pass | at least 1 |

## Implementation

`daf.hpp`, `daf.cpp`: `daf_fit()`, `daf_weights()`, `check()`. One pass is `run_pass()`, the
initial weights from the prediction `prediction_weights()`, the weights from the residuals `weights_from_residuals()`.
The propagations are the material overload of `propagate()` ([Material effects](propagation.md#material-effects)), with the probe and the material given to
`daf_fit()`. `track.hpp`: `measurement_candidate`, `site`, `daf_result`, `track`.

## Linearisation

In the first pass the propagation and the measurements are linearised at the predicted state, as
in an extended Kalman filter. In the following passes they are linearised around the smoothed track of the previous
pass: the propagation Jacobian, the noise and the energy loss are those of the reference track, and

```
h(x) = h(x_ref) + H (x - x_ref)
```

The seed and its covariance stay the same in every pass. With a single candidate per site, T = {1}, equal initial
weights and weights that stay at 1, the result is the plain filter and smoother. The candidates of a site are all
linearised at the same point, so the order in which they are applied does not change the result. A site where no
candidate is above `min_weight` is crossed without update and listed in `skipped_sites` (for the last pass). Its
weights are still recomputed after the pass, so it can come back.

## Fit direction

The filter runs through the sites in the order they are given. The direction of the fit says how that order relates to
the motion of the particle: `fit_direction::along_motion` (the default) or `fit_direction::against_motion`, the last
argument of `daf_fit()` and of `session::fit()`. It is declared by the caller and checked, never inferred from the
order of the sites.

The direction of motion is the one of the seed, `state::direction` (the sign of p_z), as for `propagate()`
([Propagator f](propagation.md#propagator-f)). The energy loss follows from it and from the order of the sites: a
propagation along the motion loses energy, one against it gains the energy that the particle lost
(`energy_loss_sign()`, [Material effects](propagation.md#material-effects)). The fit direction does not change the
propagation; it states the order that the caller intends, so that a wrong seed direction or a reversed list of sites is
reported instead of being fitted as a particle moving the other way.

**Input order.** The sites must be strictly monotonic in z, in the direction of the filter:

| Seed `direction` | Fit direction | z from site to site | Seed, usually on |
|------------------|---------------|---------------------|------------------|
| +1 | `along_motion` | increasing | the first site the particle crosses |
| +1 | `against_motion` | decreasing | the last site the particle crosses |
| -1 | `along_motion` | decreasing | the first site the particle crosses |
| -1 | `against_motion` | increasing | the last site the particle crosses |

Any other combination is `invalid_input`, with a reason that names the two sites, the seed direction and the rule. As
along the motion, the seed may be on any plane; it is the starting point of every filter pass.

**Result.** `daf_result::states`, `weights`, `residuals` and `skipped_sites` follow the order of the sites as given:
against the motion, the state on the first site the particle crosses, the one for a vertex, is `states.back()`, and
there the smoothed state is the filtered one. `daf_result::direction` records the direction. The library does not
return a second copy of the states in the order of the motion: every vector of the result is indexed by the sites as
given, and a second order for the states alone would make those indices ambiguous. A caller that needs the order of the
motion reverses the vectors.

**Why.** Along the motion, the energy loss amplifies the q/p error of the seed from layer to layer: for a particle
that stops in the tracker, a momentum slightly low stops the fit before the last site (`propagation_failed`). Against
the motion the energy only grows, the q/p error contracts along the fit and the fit cannot stop in the material. On the
protons of 100 and 200 MeV of the particle guns, the success rate goes from 29-30% along the motion to 99.6-99.7%
against it. For tracks that leave the tracker the two directions agree, but against the motion the state on the first
site is worse for hadrons with a kink of more than 50 mrad. The numbers are in
[Fit direction](validation.md#fit-direction). The direction is therefore chosen by the caller, per track; the
recommended rule is in [Engine and session](usage.md#engine-and-session).

## Seed requirements

With unknown sides, the two sides of a wire at similar weights act together as a measurement
of the time at the wire (t + L / v_w = t_{TDC}, late by the drift time) and of a track through the wire (d = 0). A
shift of the track time moves all the drift distances together. If the seed leaves the time free by more than a few
ns, the annealing can settle on a late time, with the track pulled towards the wires and the sides wrong. The position
of the seed matters much less. In the [toy](validation.md#deterministic-annealing-filter-on-toy-tracks), the fraction of sites beyond 0.5 mm where the true side gets
weight above 0.5 is 76-85% with a 10 mm, 20 ns seed, 95-99% with 10 ns on the time, and 98.7-99.9% with 5 ns or less.
With the true side given, the same fit reaches 99.8%: a true hit with a 3 sigma fluctuation has its chi2 above the
cutoff, and weight below 0.5 by construction. The variance annealing matters with a loose seed: without it, a 5 mm,
10 ns seed gives 72-82%; with a 1 mm, 2 ns seed it makes no difference. The track finder must therefore give the time
to about 2-5 ns: from the ECAL, or from a fit of the drift times of the seed hits with their sides.

## Approximations and known limitations

- the measurements and the propagation are linearised around the track of the previous pass, as above;
- sites close to the wire, where the two sides keep similar weights, pull the time late by about |d| / v_d: the time
  pull has a mean of +0.1 to +0.3 (0.1-0.2 ns) with a seed time within 2 ns ([toy results](validation.md#deterministic-annealing-filter-on-toy-tracks));
- with small stereo angles, x is measured through the stereo views only. Flipping the sides in a few u and v planes
  and moving x is a nearby local minimum. A few tracks in a thousand end in one; they give the tails of the y and ty
  pulls (0.4-0.8% beyond 5);
- the covariance of the result does not include the uncertainty of the assignment;
- along the motion, a track that stops in the tracker is lost when the momentum of the fit drifts low: fit it against
  the motion ([Fit direction](#fit-direction));
- a digit far outside the drift window (hundreds of ns) on a site with few candidates distorts the first pass, which
  gives it weight 1/n. The module that builds the sites should not offer such digits;
- with a loose seed (5 mm, 10 ns) and without the variance annealing, or with `prediction` weights, a few fits in 500
  fail after 12-17 passes with a smoothed covariance that is not positive definite ([toy results](validation.md#deterministic-annealing-filter-on-toy-tracks)).

Reference [5] is listed in [References](README.md#references).
