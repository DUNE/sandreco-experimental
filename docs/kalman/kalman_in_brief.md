# Kalman filter: the filter in brief {#kalman_in_brief}

A track fit estimates the state x of the track, with its covariance C, from the measurements of the wires it crosses.
The Kalman filter does it recursively: it follows the track one measurement site (plane) at a time, and on each plane it
combines the estimate carried from the previous planes with the measurement of that plane. After the last plane N, the
filtered state is the best estimate there, using all the measurements; a backward pass, the smoother, then gives the
best estimate on every plane. For a linear model the filter is equivalent to a least-squares fit of the whole track, but
it only ever handles 6 x 6 matrices and a scalar measurement at a time, and it can follow a trajectory that is not a
simple function (a helix in a non-uniform field, energy loss). A general introduction, including the smoother, is in
reference [1], and its application to track fitting in reference [2] (section 6).

Each plane k goes through the first three steps; the fourth runs once, backwards, at the end.

**1. Propagation.** The filtered state of plane k - 1 is carried to plane k:

```
x_{k|k-1} = f_k(x_{k-1|k-1})
C_{k|k-1} = F_k C_{k-1|k-1} F_k^T + Q_k
```

f_k is the propagator ([Propagator f](propagation.md#kalman-propagator)), F_k = df_k/dx its 6 x 6 Jacobian, the propagation matrix ([Propagation matrix F](propagation.md#kalman-propagation-matrix)), and Q_k
the 6 x 6 process noise matrix of the material crossed ([Process noise matrix Q](propagation.md#kalman-process-noise); zero without material).

**2. Measurement prediction.** The measurement model gives the value expected on plane k for the predicted state, and
its derivative row:

```
predicted = h_k(x_{k|k-1})
H_k       = dh_k/dx at x_{k|k-1}            (1 x 6)
```

h_k is the wire model ([Measurement prediction h](measurement_update.md#kalman-measurement-prediction)), H_k the projection matrix ([Projection matrix H](measurement_update.md#kalman-projection-matrix)).

**3. Filtering (update).** The measurement, with variance V ([Measurement noise V](measurement_update.md#kalman-measurement-noise)) and weight w, updates the state ([Gain K and update](measurement_update.md#kalman-update)):

```
r       = measured - predicted                                       residual
S       = H_k C_{k|k-1} H_k^T + V / w                                residual variance
K       = C_{k|k-1} H_k^T / S                                        gain (6 x 1)
x_{k|k} = x_{k|k-1} + K r                                            updated state
C_{k|k} = (I - K H_k) C_{k|k-1} (I - K H_k)^T + K (V / w) K^T        updated covariance (Joseph form)
chi2    = r^2 / (H_k C_{k|k-1} H_k^T + V)                            chi2 increment
```

**4. Smoothing.** After the last plane, a Rauch-Tung-Striebel backward pass ([Smoother](measurement_update.md#kalman-smoother)) updates every plane with
the measurements downstream of it, from k = N - 1 down to the first plane:

```
G_k     = C_{k|k} F_{k+1}^T (C_{k+1|k})^-1
x_{k|N} = x_{k|k} + G_k (x_{k+1|N} - x_{k+1|k})
C_{k|N} = C_{k|k} + G_k (C_{k+1|N} - C_{k+1|k}) G_k^T
```

| Step | Inputs | Outputs | Implemented by |
|------|--------|---------|----------------|
| 1. Propagation | x_{k-1\|k-1}, C_{k-1\|k-1}, z of plane k, particle hypothesis, field, material budget | x_{k\|k-1}, C_{k\|k-1} (with Q_k), F_k, path length | `propagate()` (`propagator.hpp`), `session::propagate()` |
| 2. Measurement prediction | x_{k\|k-1}, wire, side, calibration | predicted, H_k | `wire_time()`, `wire_position()` (`measurement.hpp`), `session::wire_time()` |
| 3. Filtering | x_{k\|k-1}, C_{k\|k-1}, predicted, H_k, measured, V, w | x_{k\|k}, C_{k\|k}, r, chi2, residual after the update | `update()` (`filter.hpp`) |
| 4. Smoothing | for every plane: x_{k\|k-1}, C_{k\|k-1}, x_{k\|k}, C_{k\|k}, F_k | x_{k\|N}, C_{k\|N} | `smooth()` (`filter.hpp`), with the steps stored as `filter_step` |

These steps are the building blocks. The [deterministic annealing filter](daf.md) runs the loop over the planes,
with steps 1 to 4, for a track whose measurements compete, and chooses among them by weights. A module can also run
the steps itself: [How a module uses it](usage.md#kalman-module-usage) shows one step of a forward fit and a fit with the deterministic annealing filter.

The [fit flow diagram](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_fit.md) (Mermaid, rendered
by GitLab only) shows the steps of `daf_fit()` in the order of the code: checks, initial weights, one forward filter and
smoother per temperature, the passes at T = 1 until the weights converge, the final pass and the `daf_status` of the
outcome.

References [1] and [2] are listed in [References](README.md#kalman-references).
