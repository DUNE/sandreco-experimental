# Kalman filter: deterministic annealing filter {#kalman_daf}

`daf_fit()` fits a track when the assignment of the measurements is ambiguous: the two sides of each
wire, and other digits on the same plane. It is the deterministic annealing filter (DAF) of reference [5]: the filter
and smoother of [Gain K and update](measurement_update.md#kalman-update) and [Smoother](measurement_update.md#kalman-smoother), iterated with weights on the competing measurements. The weights are annealed
from a high temperature down to T = 1, and the measurement variance is annealed with them. `session::fit()` calls it
with the probe and the settings of the session ([Engine and session](usage.md#kalman-engine-session)).

**The seed must give the track time to a few ns.** The time is a parameter of the fit. While the sides are not known,
it is nearly degenerate with the drift distances: see [Seed requirements](#kalman-daf-seed).

The [fit flow diagram](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_fit.md) (Mermaid, rendered
by GitLab only) shows the steps of `daf_fit()` in the order of the code: checks, initial weights, one forward filter and
smoother per temperature, the passes at T = 1 until the weights converge, the final pass and the `daf_status` of the
outcome.

## Track, sites and candidates {#kalman-daf-sites}

Header `track.hpp`. The fit works on a `kalman::track` ([Engine and session](usage.md#kalman-engine-session)). Its input is
the particle hypothesis and a list of `site`s, ordered along the motion of the particle: z increasing for
`direction = +1`, decreasing for `direction = -1`. A site is a wire plane (`z`) with its `measurement_candidate`s.
Each candidate is a wire, a measured TDC time and a side (+1 or -1), plus an opaque `id` that the fit does not use
(for example the index of the digit). A wire digit gives two candidates, one per side. Other digits on the same plane
are more candidates. The wires of a site must lie on its plane, within 1 μm. The reconstruction module builds the
sites from the digits. That, the track finder and the competition of several tracks for the same digits are outside
the library.

The particle hypothesis is the one of the track (`track::hypothesis`). It enters every propagation of the fit: time of
flight, energy loss and multiple scattering ([Propagator f](propagation.md#kalman-propagator) and [Material effects](propagation.md#kalman-material)).

## Weights {#kalman-daf-weights}

With V = sigma_t^2 (`time_resolution`, [Measurement noise V](measurement_update.md#kalman-measurement-noise)) and r_i the residual of `wire_time` for candidate i
on the smoothed state of the previous pass:

```
chi2_i = r_i^2 / (T V)
phi_i  = exp(-chi2_i / 2)
w_i    = phi_i / (sum_j phi_j + exp(-chi2_cut / (2T)))
```

The sum runs over the candidates of the same site. The cutoff term is the weight left to "none of them": a single
candidate at r^2 / V = chi2_cut gets weight 1/2 at any temperature. `daf_weights()` computes the weights with a common
scale factor, so that candidates far above the cutoff get weight 0 instead of 0 / 0. A non-finite chi2 gets weight 0.

## Passes {#kalman-daf-passes}

One pass for each temperature T of the schedule (`temperatures`):

1. weights at T from the smoothed states of the previous pass. The first pass uses the initial weights (see below);
2. forward filter: propagate site by site, with the material. At each site, update with every candidate whose weight
   is above `min_weight`, one after the other, with `update(..., weight)` and variance T V, that is T V / w ([Gain K and update](measurement_update.md#kalman-update)). With `anneal_variance = false` the variance is V / w at every temperature; the weights are the same;
3. Rauch-Tung-Striebel smoother over the pass ([Smoother](measurement_update.md#kalman-smoother)).

After the schedule, passes at T = 1 are repeated until the weights computed from the last pass differ from those it
used by no more than `convergence_threshold`, or `max_iterations` extra passes are done. `converged` says which.

## Schedule {#kalman-daf-schedule}

The schedule of the tests and of the example configuration is {81, 81, 9, 4, 1, 1}. The first
temperature is repeated: the first pass uses the initial weights, not weights computed at 81 from a track. Without the
second pass at 81 the toy loses 0.5-2% of left-right efficiency with a 1 mm, 2 ns seed, and 17-30% with a 5 mm, 10 ns
seed ([toy results](validation.md#kalman-daf-toy)). With the variance annealed, the first passes are soft
fits through the wire positions: sigma = 9 x 3.5 ns at T = 81, about 1.6 mm in drift distance. The following
temperatures sharpen them. Without the variance annealing the first pass forces the track onto the wires (see
[Seed requirements](#kalman-daf-seed)).

## Initial weights {#kalman-daf-initial-weights}

`initial_weights`:

- `equal` gives 1/n to the n candidates of each site. Every site starts with the information of one measurement: 0.5
  and 0.5 for the two sides of a wire;
- `prediction` propagates the seed to each site without updates and computes the weights at the first temperature
  with r_i^2 / (T V + H C H^T), C the covariance of the prediction. Sites far from the seed get nearly equal weights.

In the toy, `prediction` gives the same left-right efficiency as `equal` with a 5 mm, 10 ns seed, and 2-2.6% less
with a 1 mm, 2 ns seed ([toy results](validation.md#kalman-daf-toy)). The tests use `equal`.

## Final pass {#kalman-daf-final-pass}

Then one more forward filter and smoother at T = 1, with the converged weights fixed and the
covariance of the seed multiplied by `final_prior_scale` (10^4 in the tests). The states, residuals, chi2 and ndf of
the result come from this pass. The reason: in the reconstruction the track finder builds the seed from the same
digits that the fit uses, so the seed is not an independent measurement. Keeping its covariance would count those
digits twice. The covariance of the result would be too small, and chi2/ndf would be above 1: about
sum w / (sum w - 6), 1.23-1.25 in the toy ([toy results](validation.md#kalman-daf-toy)). Inflating it keeps the seed only as the starting point of the linearisation,
which in the final pass is the converged track anyway, and chi2 has mean ndf. With `final_prior_scale = 1` there is
no final pass. The result is the last pass of the annealing, with the seed counted as a measurement. Use it when the
seed is independent of the digits, for example a vertex or a track from another detector.

## Result {#kalman-daf-result}

`daf_result`, the member `fit` of the track. It holds the smoothed state on each site, the weight of each
candidate (`weights[site][candidate]`) and its residual on the smoothed state (`residuals[site][candidate]`, in ns),
the sites skipped in the last pass, the number of passes (final pass included), the convergence flag, and:

```
chi2          = sum_i w_i r_i^2 / (V + H C H^T)     candidates used in the final pass (or the last pass)
ndf           = sum_i w_i - 6                       all the weights minus the six track parameters
smoothed_chi2 = sum_i w_i r_i^2 / V                 smoothed residuals
```

In chi2, r_i and C are the residual and the covariance before the update of that candidate, and V is not scaled by
the temperature. smoothed_chi2 is smaller, about 0.8 ndf: the smoothed track follows part of the scattering. The
values of chi2/ndf in the toy are in the [toy results](validation.md#kalman-daf-toy).

## Outcome {#kalman-daf-outcome}

`daf_fit()` and `session::fit()` return a `daf_outcome`: a `daf_status` and a `reason`, which gives the
pass and the site. Failures do not throw. The result is valid only if the outcome is `ok()`; after a failure
`track::fit` is empty.

| `status` | When |
|----------|------|
| `ok` | the fit succeeded |
| `invalid_config` | the `daf_config` is not valid (`check()` explains why), or the calibration or the propagation settings are not positive (a value-initialised struct) |
| `invalid_input` | a particle hypothesis with \|q\| <= 0 or a negative mass, a seed direction other than ±1, no sites, a site without candidates, a side other than ±1, a wire off the plane of its site, sites not strictly ordered along the motion |
| `propagation_failed` | a propagation failed (track too steep, particle stopped in the material), in a pass or when propagating the seed for the initial weights |
| `not_positive_definite` | the seed, a filtered or a smoothed covariance is not positive definite, or the smoother could not invert a predicted covariance |
| `no_measurements` | in a pass every candidate of every site was below `min_weight` |

An unbound field probe throws, as in `propagate()`.

## Settings {#kalman-daf-settings}

`daf_config`, from the `"daf"` key of the engine ([Configuration](usage.md#kalman-configuration)). It has no default values. `check()`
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

## Implementation {#kalman-daf-implementation}

`daf.hpp`, `daf.cpp`: `daf_fit()`, `daf_weights()`, `check()`. One pass is `run_pass()`, the
initial weights from the prediction `prediction_weights()`, the weights from the residuals `weights_from_residuals()`.
The propagations are the material overload of `propagate()` ([Material effects](propagation.md#kalman-material)), with the probe and the material given to
`daf_fit()`. `track.hpp`: `measurement_candidate`, `site`, `daf_result`, `track`.

## Linearisation {#kalman-daf-linearisation}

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

## Seed requirements {#kalman-daf-seed}

With unknown sides, the two sides of a wire at similar weights act together as a measurement
of the time at the wire (t + L / v_w = t_{TDC}, late by the drift time) and of a track through the wire (d = 0). A
shift of the track time moves all the drift distances together. If the seed leaves the time free by more than a few
ns, the annealing can settle on a late time, with the track pulled towards the wires and the sides wrong. The position
of the seed matters much less. In the [toy](validation.md#kalman-daf-toy), the fraction of sites beyond 0.5 mm where the true side gets
weight above 0.5 is 76-85% with a 10 mm, 20 ns seed, 95-99% with 10 ns on the time, and 98.7-99.9% with 5 ns or less.
With the true side given, the same fit reaches 99.8%: a true hit with a 3 sigma fluctuation has its chi2 above the
cutoff, and weight below 0.5 by construction. The variance annealing matters with a loose seed: without it, a 5 mm,
10 ns seed gives 72-82%; with a 1 mm, 2 ns seed it makes no difference. The track finder must therefore give the time
to about 2-5 ns: from the ECAL, or from a fit of the drift times of the seed hits with their sides.

## Approximations and known limitations {#kalman-daf-limitations}

- the measurements and the propagation are linearised around the track of the previous pass, as above;
- sites close to the wire, where the two sides keep similar weights, pull the time late by about |d| / v_d: the time
  pull has a mean of +0.1 to +0.3 (0.1-0.2 ns) with a seed time within 2 ns ([toy results](validation.md#kalman-daf-toy));
- with small stereo angles, x is measured through the stereo views only. Flipping the sides in a few u and v planes
  and moving x is a nearby local minimum. A few tracks in a thousand end in one; they give the tails of the y and ty
  pulls (0.4-0.8% beyond 5);
- the covariance of the result does not include the uncertainty of the assignment;
- a digit far outside the drift window (hundreds of ns) on a site with few candidates distorts the first pass, which
  gives it weight 1/n. The module that builds the sites should not offer such digits;
- with a loose seed (5 mm, 10 ns) and without the variance annealing, or with `prediction` weights, a few fits in 500
  fail after 12-17 passes with a smoothed covariance that is not positive definite ([toy results](validation.md#kalman-daf-toy)).

Reference [5] is listed in [References](README.md#kalman-references).
