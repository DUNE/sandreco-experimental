# Kalman filter: measurement model and update

The measurement side of the filter: the drift-time and coordinate models of a single wire, their derivative row H,
the measurement variance V, the Kalman update with its weight, the smoother, and the equivalent forms of the
covariance update. The symbols are those of [Notation](conventions.md#notation).

## Measurement prediction h

**Definition.** The measurement prediction h_k gives the value that the wire of plane k should measure for a given
state on its plane. Two models are provided (header `measurement.hpp`):

- `wire_time`: the TDC time, used in the final fit;
- `wire_position`: the coordinate of the track across the wire, used in track finding.

Both need the state on the wire plane (`state.z == wire.z()`) and return a `prediction`: the predicted value and its
derivative row `H` = d(value)/d(state) ([Projection matrix H](#projection-matrix-h)).

**Two measurement models.** The two models measure different quantities of the same wire hit (formulas below):

| | `wire_time` | `wire_position` |
|-|-------------|-----------------|
| Measured value | the TDC time of the digit | 0: the track passes on the wire |
| Prediction | t_{TDC} = t + L / v_w + side * d / v_d + t0_offset | n . Delta |
| Units of the residual | ns | mm |
| Variance V ([Measurement noise V](#measurement-noise-v)) | sigma_t^2, with sigma_t = `time_resolution` | flat over the cell |
| Needs the track time | yes: t enters the prediction | no |
| Used in | final fit | track finding |

`update()` ([Gain K and update](#gain-k-and-update)) uses only the measured value, the prediction h with its row H, and V. The gain
K = C H^T / S converts the units of the measurement (ns or mm) into those of the parameters, so the same `update()`
serves both models.

*Why the raw TDC time is the measurement.* An alternative is to convert the TDC time into a distance from the wire (a
drift radius) before the fit, and to fit the radii. The conversion needs the track time, to subtract it from the TDC
time, and the position along the wire, to subtract the propagation time of the signal L / v_w. Neither is known in
advance in the spill ([State x and covariance C](conventions.md#state-x-and-covariance-c)). In the `wire_time` model they are the state parameter t and the quantity L
computed from the state, so the fit estimates them together with the trajectory instead of taking them from outside.

*Linear and non-linear model.* `wire_position` is exactly linear in the state, n . Delta = nx (x - W0x) + ny (y - W0y):
its H is exact for any state, and the update with it is a true linear Kalman filter, with no linearisation error.
`wire_time` is non-linear in the slopes (through rho and the product t_n t_u in d and L) and is linearised around the
predicted state: the update with it is an extended Kalman filter ([Gain K and update](#gain-k-and-update)).

**Wire geometry.** A wire is described by `wire_geometry`, built from its two ends in the global frame: `head` is the
readout end W0 and `tail` the far end. The models assume that the wire lies in a plane of constant z and has
a length in it. These are preconditions, not checked by the library: `sand::geoinfo` guarantees them for every wire of
the tracker ([geoinfo_tracker_stations.md](../geoinfo_tracker_stations.md#planes)), and stops at the construction of the
geometry otherwise. A wire built by hand must satisfy them: a tilted one gives wrong predictions, one of zero length
NaN. Any number of views and any stereo angle are handled in the same way.

The geometric quantities:

```
P0 = (x, y, z)            track point on the wire plane
v  = (tx, ty, 1)          track direction (not normalised); near the plane the track is P(lambda) = P0 + lambda v
W0 = head                 readout end of the wire
u  = (ux, uy, 0)          unit vector along the wire, from head to tail; the wire is W(mu) = W0 + mu u
n  = (-uy, ux)            in-plane unit normal to the wire
Delta = P0 - W0           zero z component: track point and wire are on the same plane

t_u = u . (tx, ty)        slope along the wire
t_n = n . (tx, ty)        slope across the wire
```

**Distance of closest approach d.** The signed distance of closest approach between the track line and the wire line
is the projection of Delta on their common normal v x u:

```
d = Delta . (v x u) / |v x u|
```

With v x u = (-uy, ux, uy tx - ux ty) and Delta_z = 0, the numerator is n . Delta; the norm is

```
|v x u|^2 = uy^2 + ux^2 + (uy tx - ux ty)^2 = 1 + t_n^2 = rho^2
```

so that

```
d = n . Delta / rho,    rho = sqrt(1 + t_n^2)
```

d is positive when the track passes on the side of n. For a track perpendicular to the planes it is the distance on
the plane; a slope across the wire shortens it by a factor 1/sqrt(1 + t_n^2) = 1/rho.

**Position along the wire L.** L is the distance from the readout end of the point of the wire closest to the track:
the value of mu that minimises `|P0 + lambda v - W0 - mu u|^2` over lambda and mu. Setting both derivatives to zero,

```
lambda (v.v) - mu (u.v) = -Delta.v
lambda (u.v) - mu       = -Delta.u          (u.u = 1)
```

and eliminating lambda:

```
L = (Delta.u - (Delta.v)(u.v)/(v.v)) / (1 - (u.v)^2/(v.v))
```

Since v.v = 1 + t_u^2 + t_n^2, u.v = t_u and Delta.v = (Delta.u) t_u + (n.Delta) t_n, this is also

```
L = Delta.u - (n.Delta) t_n t_u / rho^2
```

the form used for the derivatives ([Projection matrix H](#projection-matrix-h)). The denominator rho^2 = 1 + t_n^2 is at least 1.

**TDC time model (`wire_time`).** The TDC time is predicted as

```
t_{TDC} = t + L / v_w + side * d / v_d + t0_offset
```

with t the track time on the wire plane, v_w the signal speed along the wire, v_d the drift velocity and t0_offset a
fixed electronics offset (all from `reco_calibration`).

**Drift relation (`drift_model`).** The drift term is written with the relation between drift distance and drift time of
the cell (x-t relation), `reco_calibration::drift`. Today it is linear, with the constant drift velocity v_d:

| Function | Gives | Formula |
|---|---|---|
| `drift_model::time()` | the drift time for a radius r | r / v_d |
| `drift_model::radius()` | the radius for a drift time, the inverse | v_d * time |
| `drift_model::dtime_dradius()` | the slope, used by [H](#projection-matrix-h) | 1 / v_d |

The relation is continued to negative values as an odd function, time(-r) = -time(r), so the drift term is side * time(d)
with the signed distance d.

**Why side * d.** The drift time is |d| / v_d whichever side the track passes, but |d| is not differentiable at d = 0,
and the Kalman update needs the derivative. The model therefore uses side * d, with the left-right hypothesis `side`
(+1 or -1) fixed during the update:

- with the right hypothesis (side = sign of d) the term equals |d| / v_d;
- with the wrong hypothesis it predicts a negative drift time, and the residual is about 2 |d| / v_d: large far from
  the wire, where the [deterministic annealing filter](daf.md) gives the wrong hypothesis a low weight, and
  comparable with the time resolution sigma_t close to it, where the two hypotheses predict nearly the same time and
  cannot be told apart.

The model is smooth across the wire for each hypothesis, which is what the annealing needs.

**Coordinate model (`wire_position`).** The signed coordinate of the track across the wire, on the wire plane:

```
value = n . Delta,    H = (nx, ny, 0, 0, 0, 0)
```

Used in track finding, with the wire position as measurement (value 0) and a flat error ([Measurement noise V](#measurement-noise-v)).

**Implementation.** `drift_model.hpp`: `drift_model`. `measurement.hpp`, `measurement.cpp`: `wire_geometry`,
`reco_calibration`, `prediction`, `wire_time()`, `wire_position()`; `detail::wire_distance()` computes d and L.
A session gives its calibration to `wire_time()` with `session::calibration()`. The normal n is
`wire_geometry::normal()`.

**Inverses of the time model.** The same file has the time model solved for its other quantities; the other libraries
and the modules call these functions and do not write the formulas again.

| Function | Gives | Formula |
|---|---|---|
| `wire_side()` | the side on which a state passes | +1 if d >= 0, otherwise -1 |
| `drift_radius()` | the drift distance for a state and a TDC | v_d (t_{TDC} - t - L / v_w - t0_offset) |
| `crossing_time()` | the interval of the track time t for a TDC alone | from t_{TDC} - (r_{max} / v_d + length / v_w + t0_offset) to t_{TDC} - t0_offset |

`drift_radius()` gives side * d when the TDC is the predicted one. In `crossing_time()`, r_{max} is the maximum drift
radius of the cell and length the length of the wire.

**Approximations.** The track is a straight line near the wire plane (the curvature over a drift cell is negligible);
the drift is linear in the distance (constant drift velocity, `drift_model`); the time of flight from the plane to the
closest approach point is neglected.

## Projection matrix H

**Definition.** H_k = dh_k/dx is the 1 x 6 derivative row of the measurement model with respect to the state on the
wire plane: it projects a change of the state onto a change of the predicted measurement. It is returned with the
predicted value in `prediction::H`.

**Formula and derivation.** H is computed analytically from the side-fixed model of [Measurement prediction h](#measurement-prediction-h). With Delta, t_u and
t_n as in [Measurement prediction h](#measurement-prediction-h), a = u . Delta, b = n . Delta and rho = sqrt(1 + t_n^2):

```
d = b / rho                          L = a - b t_n t_u / rho^2

dd/db   = 1 / rho                    dL/da   = 1
dd/dt_n = -b t_n / rho^3             dL/db   = -t_n t_u / rho^2
                                     dL/dt_u = -b t_n / rho^2
                                     dL/dt_n = -b t_u (1 - t_n^2) / rho^4
```

x and y enter through a and b (da/dx = ux, db/dx = nx, da/dy = uy, db/dy = ny), tx and ty through t_u and t_n
(dt_u/dtx = ux, dt_n/dtx = nx, dt_u/dty = uy, dt_n/dty = ny), q/p does not enter:

```
dt_{TDC}/dx  = ux (dL/da)/v_w   + nx [ (dL/db)/v_w   + side (dd/db)/v_d   ]
dt_{TDC}/dy  = uy (dL/da)/v_w   + ny [ (dL/db)/v_w   + side (dd/db)/v_d   ]
dt_{TDC}/dtx = ux (dL/dt_u)/v_w + nx [ (dL/dt_n)/v_w + side (dd/dt_n)/v_d ]
dt_{TDC}/dty = uy (dL/dt_u)/v_w + ny [ (dL/dt_n)/v_w + side (dd/dt_n)/v_d ]
dt_{TDC}/d(q/p) = 0
dt_{TDC}/dt     = 1
```

For `wire_position` the row is H = (nx, ny, 0, 0, 0, 0) ([Measurement prediction h](#measurement-prediction-h)).

**Implementation.** `wire_time()` and `wire_position()` in `measurement.cpp` fill `prediction::H` (`row_t`, a
6-vector used as a row).

**Approximations.** Those of the model ([Measurement prediction h](#measurement-prediction-h)): H is exact for the side-fixed straight-line model; the side is
not a differentiable parameter and stays fixed.

## Measurement noise V

**Definition.** V is the variance of the measured value, a scalar (1 x 1) for the single-wire measurements of this
library. It is an argument of `update()`: the caller supplies it.

**TDC time.** The variance of the measured time in the update is sigma_t^2, where sigma_t is
`reco_calibration::time_resolution` (key `calibration.time_resolution`): the total resolution on the measured time,
the TDC resolution plus the intrinsic spatial resolution of the cell divided by the drift velocity,

```
V = sigma_t^2 = sigma_{TDC}^2 + (sigma_x / v_d)^2
```

The current fast digitizations (`drift_fast_digi`, `stt_fast_digi`) smear only the TDC time, with their `sigma_tdc`,
so with them sigma_t = sigma_{TDC}. A separate spatial term sigma_x will be added when the digitization models it.

**Wire coordinate.** For `wire_position` the measured value is the wire position (0) and the variance, flat over the
cell, is chosen by the caller: pitch^2 / 12 is the variance of a flat distribution over a cell of width pitch, and
max_radius^2 / 3 that of a flat distribution over a cell of radius max_radius.

**Implementation.** `reco_calibration::time_resolution`, configured in the engine ([Configuration](usage.md#configuration)); the caller passes
`cal.time_variance()` (its square) as the `variance` argument of `update()` ([How a module uses it](usage.md#how-a-module-uses-it)). The pulls of the
[toy fits](validation.md#toy-fits), which smear the TDC time with sigma_t and fit with V = sigma_t^2, check it.

**Approximations.** sigma_t is the same for every wire and does not depend on the distance from the wire.

## Gain K and update

**Definition.** `update(state, prediction, measured, variance, weight)` adds one scalar measurement with variance V to
the predicted state (x_{k|k-1}, C_{k|k-1}) on the measurement plane k. The prediction gives the predicted value,
predicted = h_k(x_{k|k-1}), and the row H. The gain K is the 6 x 1 vector that sets how much the residual moves each
parameter.

**Formula.**

```
r = measured - predicted(x_{k|k-1})               residual
S = H C_{k|k-1} H^T + V / w                       variance of the residual
K = C_{k|k-1} H^T / S                             gain (a 6-vector)
x_{k|k} = x_{k|k-1} + K r
C_{k|k} = (I - K H) C_{k|k-1} (I - K H)^T + K (V / w) K^T
```

**Weight.** The weight w scales the measurement variance as V / w: a measurement with a small weight pulls the state
less. It is the hook for the [deterministic annealing filter](daf.md), where each wire side enters with its own
weight in (0, 1]; w = 1 is the ordinary Kalman update, and is the default value of the argument. Weights above 1 are
accepted: they scale the variance down (V / w < V), as for a more precise measurement. The weight must be positive:
with w = 0 the variance V / w is infinite and the covariance becomes NaN (0 times infinity in the Joseph form), and a
negative weight is a negative variance, so `update()` throws `std::invalid_argument` for w <= 0 and for NaN instead of
returning a corrupted state. A caller that gives a measurement no weight skips the update.

**Joseph form: derivation.** Let x be the true state on plane k, e_{k|k-1} = x_{k|k-1} - x the error of the prediction
and eps = measured - h_k(x) the error of the measurement, with zero mean and

```
<e_{k|k-1} e_{k|k-1}^T> = C_{k|k-1},    <eps^2> = V,    <e_{k|k-1} eps> = 0     (prediction and measurement independent)
```

To first order, r = measured - h_k(x_{k|k-1}) = eps - H e_{k|k-1}, so the error of the updated state is

```
e_{k|k} = x_{k|k} - x = e_{k|k-1} + K (eps - H e_{k|k-1}) = (I - K H) e_{k|k-1} + K eps
```

and its covariance, the cross terms vanishing because e_{k|k-1} and eps are independent, is

```
C_{k|k} = <e_{k|k} e_{k|k}^T> = (I - K H) C_{k|k-1} (I - K H)^T + K V K^T          (Joseph form)
```

Nothing in this derivation uses the value of K: the Joseph form is the covariance of the updated state for any gain.

**Why the Joseph form.** It is a sum of two positive semidefinite terms, so it is positive semidefinite for any gain,
and a gain perturbed by rounding gives an error of second order in the perturbation. The short form loses symmetry and
positive definiteness under rounding when the measurement is precise; the information form needs two 6 x 6 inversions
and is fragile with an inflated prior. The result is symmetrised, as (C + C^T) / 2. The other forms and the conditions
of their equivalence with the Joseph form are in [Equivalent forms of the covariance update](#equivalent-forms-of-the-covariance-update).

**Outputs.**

```
chi2           = r^2 / (H C_{k|k-1} H^T + V)      predicted chi2 increment, with the unweighted V
residual       = r
residual_after = r - (H K) r = r (V / w) / S
```

The chi2 increment uses the unweighted variance, so that it measures the compatibility of the measurement with the
prediction independently of the weight; for w = 1 it is r^2 / S. The residual after the update is the linearised
residual of the updated state: measured - predicted(x_{k|k}) to first order in x_{k|k} - x_{k|k-1}.

**Implementation.** `filter.hpp`, `filter.cpp`: `update()` returns an `update_result` (`out`, `residual`, `chi2`,
`residual_after`); the locals `S`, `K` and `IKH` are S, K and I - K H. The code follows the formulas in matrix form,
with `ROOT::Math::TensorProd` for the outer products K H and K K^T. The covariance is symmetrised with
`detail::symmetrize()`, which returns (C + C^T) / 2. The formulas are those of references [1] and [2]; the pulls of
the [toy fits](validation.md#toy-fits) check the update.

**Approximations.** The measurement model is linearised around x_{k|k-1} (extended Kalman filter): the update is
exact for a linear model, such as `wire_position`, and for the non-linear `wire_time` the residual after the update is
first order ([Measurement prediction h](#measurement-prediction-h), "Two measurement models").

## Smoother

**Definition.** `smooth(steps)` is a Rauch-Tung-Striebel smoother (reference [1]) over the steps of a forward filter
pass: it gives on every plane the estimate that uses all the measurements of the track, upstream and downstream.

**Formula.** With x_{k|k} the filtered state on plane k, x_{k+1|k} the state predicted on plane k+1 from plane k,
F_{k+1} the transport Jacobian from plane k to plane k+1 and N the last plane:

```
G_k     = C_{k|k} F_{k+1}^T (C_{k+1|k})^-1
x_{k|N} = x_{k|k} + G_k (x_{k+1|N} - x_{k+1|k})
C_{k|N} = C_{k|k} + G_k (C_{k+1|N} - C_{k+1|k}) G_k^T
```

starting from x_{N|N}, C_{N|N} (the last filtered state) and going backwards.

**What `filter_step` stores.** Each `filter_step` stores what the smoother needs at its plane: `predicted`
(x_{k|k-1}, C_{k|k-1}), `filtered` (x_{k|k}, C_{k|k}) and `F` (F_k, the Jacobian from the previous plane; unused for
the first step). Since the predicted covariance is stored as it was used by the filter, process noise added to it in
the prediction is included automatically.

**Implementation.** `smooth()` in `filter.cpp`; the gain is the local `Gk`, the difference C_{k+1|N} - C_{k+1|k}
the local `dC`, and the smoothed covariance is symmetrised with `detail::symmetrize()`, as in the update ([Gain K and update](#gain-k-and-update)). The function returns nothing if a predicted covariance cannot be inverted. The smoothed pulls on the first plane
of the [toy fits](validation.md#toy-fits) check it.

**Approximations.** Those of the filter: the smoother uses the Jacobians of the forward pass, linearised around the
filtered states.

## Equivalent forms of the covariance update

With S = H C_{k|k-1} H^T + V and the optimal gain K = C_{k|k-1} H^T S^-1 (S is a scalar here, so S^-1 = 1/S), the
Joseph form ([Gain K and update](#gain-k-and-update)) reduces to two other forms in common use. Expanding it:

```
C_{k|k} = C_{k|k-1} - K H C_{k|k-1} - C_{k|k-1} H^T K^T + K (H C_{k|k-1} H^T + V) K^T
        = C_{k|k-1} - K H C_{k|k-1} - C_{k|k-1} H^T K^T + K S K^T
```

and for the optimal gain K S K^T = C_{k|k-1} H^T S^-1 S K^T = C_{k|k-1} H^T K^T, so the last two terms cancel:

```
C_{k|k} = C_{k|k-1} - K H C_{k|k-1} = (I - K H) C_{k|k-1}                          (short form)
```

The short form is also the information form

```
C_{k|k} = [ C_{k|k-1}^-1 + H^T V^-1 H ]^-1                                         (information form)
```

To show it, multiply the bracket by the short form and use C_{k|k-1}^-1 K = H^T S^-1 and
H K = H C_{k|k-1} H^T S^-1 = (S - V) S^-1 = I - V S^-1:

```
[ C_{k|k-1}^-1 + H^T V^-1 H ] (C_{k|k-1} - K H C_{k|k-1})
  = I - H^T S^-1 H C_{k|k-1} + H^T V^-1 H C_{k|k-1} - H^T V^-1 (I - V S^-1) H C_{k|k-1}
  = I - H^T S^-1 H C_{k|k-1} + H^T V^-1 H C_{k|k-1} - H^T V^-1 H C_{k|k-1} + H^T S^-1 H C_{k|k-1}
  = I
```

This is the Woodbury identity, [P^-1 + H^T V^-1 H]^-1 = P - P H^T (V + H P H^T)^-1 H P, with P = C_{k|k-1}.

**Conditions of the equivalence.** The three forms are equal when

- the gain is the optimal one, K = C_{k|k-1} H^T S^-1 (the Joseph form holds for any K; the short and the information
  forms only for this one);
- for the information form, C_{k|k-1} and V are invertible;
- the arithmetic is exact.

With a weight, V becomes V / w everywhere: in S, in the second term of the Joseph form and in the information form
(V^-1 becomes w V^-1).

References [1] and [2] are listed in [References](README.md#references).
