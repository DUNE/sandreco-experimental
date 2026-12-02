# Kalman filter library for the tracker

This page describes the Kalman filter library of the SAND tracker: what it computes, with which formulas, and where in
the code. It assumes that the reader knows what a track fit is, but not this code.

## 0. Introduction and conventions

### 0.1 What the library does

The complex data module `sand_tracker_kalman`, in `src/data/tracker/kalman/`, contains the math of the track fit for the
SAND tracker: the track state, its propagation through the magnetic field and the material, the measurement models for a
single wire, the Kalman update, the smoother and the deterministic annealing filter, which fits a track whose
measurements compete (the two sides of a wire, other digits on the same plane). Nothing in it is specific to one tracker technology: the measurement
model applies to drift chambers and straw tubes alike, and is the same model used by the fast digitizations
`drift_fast_digi` and `stt_fast_digi`.

What the library does not do:

- no pattern recognition: it does not decide which digits belong to a track. The caller gives it the candidate
  measurements of one track; the deterministic annealing filter weighs them, the two sides of each wire included
  (section 2.11);
- no digit reading and no geometry access: it knows nothing about digits or about the geometry service. The
  reconstruction modules read the digits and the wire descriptions, build the inputs described below and call the
  library, so a change in the digit format or in the geometry only affects the modules;
- no configuration in the functions: they take field, material, calibration and settings as arguments. The shared
  configuration (reconstruction calibration, propagation settings, settings of the deterministic annealing filter) is
  held by the engine, a complex data object configured once per job; the field is the one of `sand::geoinfo`, and the
  material is chosen by the `"material_model"` key of the engine (section 3).

The library is two targets in `src/data/tracker/kalman/`, with headers included as `<kalman/...>`:

- the core, `sand_tracker_kalman`: `state.hpp`, `particle.hpp`, `propagator.hpp`, `material.hpp`, `measurement.hpp`,
  `filter.hpp`, `track.hpp`, `daf.hpp` and `session.hpp`. It takes the field as a `sand::field_probe`, the material as
  a `sand::material_probe`, the wire as a `wire_geometry`, the particle as a `particle_hypothesis`, and the calibration
  and settings as values. It depends on ROOT `SMatrix` (`ROOT::MathCore`), on the CLHEP units and constants of the
  Geant4 installation (header only), on `sand_magnetic_field` and on the types of the material component,
  `sand_material` ([src/data/common/material](../src/data/common/material/README.md)); not on the geometry, nor on
  the material table (`sand_material_table`, which links the geometry and the Geant4 materials library), nor on the
  particle table, so its tests load no geometry;
- the engine layer, `sand_tracker_kalman_engine`: `engine.hpp` (the complex data object), `hypothesis.hpp`
  (`hypothesis_from_pdg()`) and `station_material.hpp` (`station_material_budget`, section 2.10). It depends on the
  core, on `sand_geoinfo`, on `sand_particle_table` and on `sand_material_table`.

Both use ufw, through the helper that declares the complex data libraries. A reconstruction module links
`sand_tracker_kalman_engine`, which brings the core.

The document reads top to bottom: section 1 summarises the Kalman filter and names the vectors and matrices it
uses; section 2 describes each of them, with its formula, the code that computes it and its approximations, and ends
with the deterministic annealing filter, which iterates them; sections 3 to 5 cover the configuration, the planned extensions, the tests and the validation; appendix A relates the state to
the helix parametrisation of other SAND track fits, and appendix B gives the equivalent forms of the covariance update.
The Doxygen documentation of each function points to its section here.

### 0.2 Units, frame and field

| Quantity | Unit |
|----------|------|
| length   | mm   |
| time     | ns   |
| momentum, mass, energy | MeV |
| magnetic field | T (a plain number) |
| charge | e |

Lengths, times and energies are the CLHEP internal units, so CLHEP values can be used directly. The constants come
from `<Geant4/CLHEP/Units/PhysicalConstants.h>` and `<Geant4/CLHEP/Units/SystemOfUnits.h>`, with qualified names
(`CLHEP::c_light`, `CLHEP::tesla`, ...); the `G4*.hh` wrappers are not used, because they put short names such as
`m`, `s`, `g` in the global namespace. The speed of light is `CLHEP::c_light` = 299.792458 mm/ns.

All positions, directions and field values are in the global frame of the geometry. The z axis plays a special role:
the tracker measures the trajectory on planes of constant z, and z is the independent variable of the track
description (section 2.1).

The magnetic field of a job is owned by `sand::geoinfo` and configured by its `"field_model"` key; its types
(`sand::magnetic_field`, `sand::uniform_field`, `sand::field_probe`) are in `sand_magnetic_field`
(`src/data/common/magnetic_field/README.md`). The core reads it through a `sand::field_probe`. The field is a number
in tesla everywhere, as the probe returns it; it is not converted to the CLHEP internal unit (where `CLHEP::tesla` =
0.001). The curvature constant
`kappa` is therefore derived, not written:

```
kappa = CLHEP::c_light * CLHEP::tesla = 0.299792458   [MeV / (mm T)]

p [MeV] = kappa * |q| * B [T] * R [mm]        (q in units of e)
```

The material model has one more exception: the density and <Z/A> of a material (`sand::material_properties`) are in
g/cm3 and mol/g, as in the PDG tables (section 2.10).

### 0.3 Notation

The formulas are plain text, so that they read the same in GitLab and in Doxygen: `a . b` is the scalar product,
`a x b` the vector product, `|a|` the norm, `M^T` the transpose, `M^-1` the inverse. Each symbol has one meaning in the
whole document and in the Doxygen documentation; subscripts of more than one character are in braces (`x_{k|k}`), and
a subscript makes a different symbol (`v` and `v_d`). The state vector always has a plane label or an argument
(`x_{k|j}`, `x(z)`), the coordinate x never. In the "Dimension" column n is a column vector with n components, n x m a
matrix (H is 1 x 6, a row) and an empty cell a scalar; "Name in the code" gives a struct member (`prediction::H`) or a
local variable followed by its function (`S` (`update()`)). The table lists the symbols used in more than one section;
the others are defined where they appear.

| Symbol | Meaning | Unit | Dimension | Name in the code |
|--------|---------|------|-----------|------------------|
| x, y, z | global coordinates; z is also the independent variable and labels the planes | mm | | `state::par[X]`, `state::par[Y]`, `state::z` |
| tx, ty | slopes dx/dz, dy/dz | | | `state::par[TX]`, `state::par[TY]` |
| q, \|q\| | charge, in units of e; its absolute value, part of the particle hypothesis | e | | sign: `state::charge()`; `particle_hypothesis::abs_charge` |
| p, p_{perp} | momentum, p = \|q\| / \|q/p\|; its component perpendicular to the field | MeV | | `momentum(state, particle_hypothesis)`; — |
| q/p | charge over momentum | 1/MeV | | `state::par[QOP]` |
| t | time at which the track crosses a plane | ns | | `state::par[T]` |
| m | mass of the particle hypothesis | MeV | | `particle_hypothesis::mass`; argument `hyp` of `propagate()`, from `hypothesis_from_pdg()` (engine layer) |
| beta, E | velocity over c; energy | MeV (E) | | 1/beta: `g` (`detail::derivatives()`) |
| c, kappa | `CLHEP::c_light`; curvature constant `CLHEP::c_light * CLHEP::tesla` | mm/ns, MeV/(mm T) | | `CLHEP::c_light`; `kappa` (`propagator.cpp`) |
| B = (Bx, By, Bz) | magnetic field | T | 3 | `sand::field_probe::field_at()`; `detail::field_vector` in `detail::derivatives()` |
| sigma | sign of p_z: the `direction` of the state | | | `state::direction` |
| x(z), x_{k\|j} | state vector (x, y, tx, ty, q/p, t) at z; on plane k, using the measurements up to plane j | | 6 | `state::par` (`vector_t`) |
| C, C_{k\|j} | covariance of the state vector | | 6 x 6 | `state::cov` (`sym_matrix_t`) |
| k, N | plane index; index of the last plane | | | index in the vector of `filter_step` given to `smooth()` |
| f_k | propagator: the state on plane k as a function of the state on plane k - 1 | | 6 -> 6 | `propagate()` |
| F, F_k | propagation matrix (transport Jacobian) df_k/dx; from plane k - 1 to plane k | | 6 x 6 | `propagation_result::F`, `filter_step::F` (`matrix_t`) |
| Q, Q_k | process noise matrix; added on plane k: multiple scattering in the layers crossed | | 6 x 6 | `material_effects::noise` (`material_step()`) |
| v, \|v\| | track direction (tx, ty, 1), not normalised; its norm sqrt(1 + tx^2 + ty^2) | | 3 | \|v\|: `nv` (`detail::derivatives()`) |
| tau | unit tangent to the track, sigma v / \|v\| | | 3 | `state::direction_cosines()` |
| s | path length along the track | mm | | `propagation_result::path_length` |
| Delta z, Delta s | thickness of a layer along z; path length of the track in it, Delta s = Delta z \|v\| | mm | | `sand::material_layer::thickness`; `layer_path_length()` |
| X0 | radiation length of a layer | mm | | `sand::material_properties::radiation_length` (`material_layer::material`) |
| theta0 | rms of the projected multiple scattering angle in a layer | rad | | `highland_theta0()` |
| dE/dx | mean energy loss per unit length | MeV/mm | | `bethe_bloch()` |
| P, P0 | point on the track; track point on the wire plane | mm | 3 | P0: (`par[X]`, `par[Y]`, `z`) |
| phi, A | right-hand side dx(z)/dz of the equations of motion; its Jacobian dphi/dx | | 6; 6 x 6 | outputs `f`, `A` of `detail::derivatives()` |
| R | radius of the helix | mm | | — (used in the tests) |
| W0 | readout end (head) of a wire | mm | 3 | `wire_geometry::head()` |
| u = (ux, uy, 0) | unit vector along the wire, from W0 to the far end | | 3 | `wire_geometry::along()` |
| n = (-uy, ux) | in-plane unit normal to the wire | | 2 | `nx`, `ny` (`wire_time()`) |
| d | signed distance of closest approach between track and wire | mm | | output `d` of `detail::wire_distance()` |
| L | distance from W0 of the point of the wire closest to the track | mm | | output `L` of `detail::wire_distance()` |
| side | left-right hypothesis, +1 or -1 | | | argument `side` of `wire_time()` |
| v_d, v_w | drift velocity; signal speed along the wire | mm/ns | | `reco_calibration::drift_velocity`, `reco_calibration::wire_velocity` |
| t0_offset | fixed electronics offset | ns | | `reco_calibration::t0_offset` |
| t_{TDC} | TDC time | ns | | `prediction::value` of `wire_time()`; argument `measured` of `update()` |
| sigma_t, sigma_{TDC}, sigma_x | total time resolution (`time_resolution`); TDC resolution; intrinsic spatial resolution | ns, ns, mm | | `reco_calibration::time_resolution`; `sigma_tdc` of the fast digitizations; — |
| h_k | measurement prediction on plane k: the predicted value as a function of the state | | 6 -> 1 | `wire_time()`, `wire_position()` |
| measured, predicted | measured value; value predicted by a measurement model, h_k(x) | | | argument `measured` of `update()`; `prediction::value` |
| H, H_k | projection matrix: derivative row d(predicted)/dx of a measurement model; on plane k | | 1 x 6 | `prediction::H` (`row_t`, stored as a 6-vector) |
| V, w, w_i | measurement variance (time_resolution^2 for `wire_time`); weight of the measurement; in the deterministic annealing filter, weight of candidate i of a site | | 1 x 1; scalar | arguments `variance` and `weight` of `update()`; `daf_result::weights` |
| r, S, K | residual; its variance; Kalman gain | | scalar; scalar; 6 | `update_result::residual`; `S` (`update()`); `K` (`update()`) |
| chi2 | chi2 increment of a measurement | | | `update_result::chi2` |
| I | identity matrix | | 6 x 6 | `ROOT::Math::SMatrixIdentity` |
| G_k | smoother gain on plane k | | 6 x 6 | `Gk` (`smooth()`) |
| T | annealing temperature of the deterministic annealing filter | | | `daf_config::temperatures` |
| chi2_cut | cutoff chi2 of the weights of the deterministic annealing filter | | | `daf_config::chi2_cut` |
| ndf | number of degrees of freedom of a fitted track: the sum of the weights minus 6 | | | `daf_result::ndf` |

## 1. The Kalman filter in brief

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

f_k is the propagator (section 2.2), F_k = df_k/dx its 6 x 6 Jacobian, the propagation matrix (section 2.3), and Q_k
the 6 x 6 process noise matrix of the material crossed (section 2.4; zero without material).

**2. Measurement prediction.** The measurement model gives the value expected on plane k for the predicted state, and
its derivative row:

```
predicted = h_k(x_{k|k-1})
H_k       = dh_k/dx at x_{k|k-1}            (1 x 6)
```

h_k is the wire model (section 2.5), H_k the projection matrix (section 2.6).

**3. Filtering (update).** The measurement, with variance V (section 2.7) and weight w, updates the state (section
2.8):

```
r       = measured - predicted                                       residual
S       = H_k C_{k|k-1} H_k^T + V / w                                residual variance
K       = C_{k|k-1} H_k^T / S                                        gain (6 x 1)
x_{k|k} = x_{k|k-1} + K r                                            updated state
C_{k|k} = (I - K H_k) C_{k|k-1} (I - K H_k)^T + K (V / w) K^T        updated covariance (Joseph form)
chi2    = r^2 / (H_k C_{k|k-1} H_k^T + V)                            chi2 increment
```

**4. Smoothing.** After the last plane, a Rauch-Tung-Striebel backward pass (section 2.9) updates every plane with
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

These steps are the building blocks. The deterministic annealing filter (section 2.11) runs the loop over the planes,
with steps 1 to 4, for a track whose measurements compete, and chooses among them by weights. A module can also run
the steps itself: section 3.3 shows one step of a forward fit and a fit with the deterministic annealing filter.

## 2. Building blocks

Each building block below gives its definition, formula, implementation and approximations, in the order in which the
filter uses them; the tests of each block are listed in section 5.1.

### 2.1 State x and covariance C

**Definition.** The state is defined on a plane of constant `z` (header `state.hpp`, struct `state`):

| Index | Parameter | Meaning |
|-------|-----------|---------|
| `X`, `Y` | x, y | position on the plane [mm] |
| `TX`, `TY` | tx, ty | slopes dx/dz, dy/dz |
| `QOP` | q/p | charge over momentum [1/MeV], q in units of e |
| `T` | t | time at which the particle crosses the plane [ns] |

```
x = (x, y, tx, ty, q/p, t)        at the plane z
```

The time is part of the state, so the fit determines the track time together with the trajectory. This is needed
inside the 10 μs spill, where the time of each track is not known in advance. For the same reason the measurement
of the final fit is the raw TDC time and not a drift distance computed before the fit, which would need the track time
from outside (section 2.5, "Two measurement models"). The track t0, in the sense used by the reconstruction, is the
value of t on the first (or vertex) plane.

The covariance `C` is the symmetric 6 x 6 matrix of the same parameters, in the same order and units
(`sym_matrix_t`).

**Direction and z as the independent variable.** The independent variable is `z`: the trajectory is described by its
crossings of planes at fixed z, which is where the tracker measures it. Consequences:

- the state also carries `direction` = sigma = sign(p_z), +1 for a particle moving towards larger z and -1 towards
  smaller z. The slopes keep their meaning as dx/dz and dy/dz in both cases; the direction of motion is
  tau = sigma v / |v|, with v = (tx, ty, 1);
- a track parallel to the planes (p_z = 0) cannot be represented: its slopes are infinite. The propagation stops
  when |tx| or |ty| exceed `propagator_config::max_slope`, which happens for tracks that curl back in the field;
- the direction is a property of the particle, not of the propagation: propagating a state to a plane behind it
  runs the equations backwards and keeps `direction`.

**Charge and momentum.** The state carries q/p, with q the signed charge in units of e, and not p: the curvature
depends on q/p only (section 2.2), so the state describes the trajectory of a particle of any charge. The momentum
needs the absolute charge |q|, which is part of the particle hypothesis (below):

```
p = |q| / |q/p|
```

It is computed by the free function `momentum(state, particle_hypothesis)`, which uses only the `abs_charge` of the
hypothesis. It is a free function of the state and the hypothesis, rather than a member of `state`, because the state
alone does not know |q|: an alpha (|q| = 2) and a unit charge with the same q/p have momenta that differ by a factor 2.
`state::charge()` returns the sign of q/p, that is the sign of the charge.

**Particle hypothesis.** The struct `particle_hypothesis` (`particle.hpp`) holds the mass m [MeV] and the absolute
charge |q| [e] of the particle assumed by the fit. The core takes it as a value and does not know where it comes from:
it is an argument of `propagate()` and `session::propagate()`, and `momentum()` and the material functions (section
2.10) take it too. `propagate()` throws
`std::invalid_argument` if |q| is not positive or m is negative (or either is NaN).

In a job the hypothesis of a species comes from the engine layer: `hypothesis_from_pdg(particle_table, pdg)`
(`hypothesis.hpp`) reads `sand::particle_table`, with m = `particle_table::mass()` (MeV) and |q| =
|`particle_table::charge()`| (e). It throws `std::invalid_argument` for a code that is not in the table, for a neutral
particle and for a negative mass. The table copies ROOT's, which has no nuclei: the alpha (1000020040) and the other
light nuclei come from the extra table `particle_table/light_nuclei.json` (key `extra_table` of
`sand::particle_table`). Tests and standalone tools build the `particle_hypothesis` directly.

**Straight tracks.** A straight track has q/p = 0. `momentum()` returns `HUGE_VAL` for it and `state::charge()`
returns 0; its time of flight is described in section 2.2.

**Implementation.** `state.hpp`: struct `state` (`z`, `par`, `cov`, `direction`, and the helpers `charge()`,
`direction_cosines()`), the free function `momentum()`, the index enum `par` and the matrix types `vector_t`,
`matrix_t`, `sym_matrix_t`, `row_t`. `particle.hpp`: `particle_hypothesis`. Engine layer: `hypothesis.hpp`,
`hypothesis.cpp`: `hypothesis_from_pdg()`.

### 2.2 Propagator f

**Definition.** The propagator f_k gives the state on plane k from the state on plane k - 1 by integrating the
equations of motion of a charged particle in the magnetic field. `propagate(state, z_target, hyp, probe, config)`
moves a state to another plane with a fourth-order Runge-Kutta in z and transports its covariance (section 2.3).

**Equations of motion.** For a particle of charge q (in units of e) and momentum p in a static magnetic field, with s
the path length, P the position and `tau = dP/ds` the unit tangent, the Lorentz force gives

```
d^2 P / ds^2 = dtau/ds = kappa * (q/p) * (tau x B)
```

(B in T, lengths in mm, p in MeV). With z as independent variable, sigma = sign(p_z) and v = (tx, ty, 1):

```
dP/dz = v,    tau = sigma * v / |v|,    ds/dz = 1 / tau_z = sigma * |v|,    |v| = sqrt(1 + tx^2 + ty^2)
```

Since tx = tau_x / tau_z,

```
dtx/dz = (ds/dz) * d(tau_x / tau_z)/ds = sigma * |v| * (tau_x' tau_z - tau_x tau_z') / tau_z^2       (' = d/ds)
```

and with tau' = kappa (q/p) (tau x B), where

```
tau x B = (tau_y B_z - tau_z B_y, tau_z B_x - tau_x B_z, tau_x B_y - tau_y B_x)
```

dividing by tau_z^2 leaves only the slopes:

```
dtx/dz  = sigma * kappa * (q/p) * |v| * ( tx*ty*Bx - (1 + tx^2)*By + ty*Bz )
dty/dz  = sigma * kappa * (q/p) * |v| * ( (1 + ty^2)*Bx - tx*ty*By - tx*Bz )
```

The other components:

```
dx/dz   = tx
dy/dz   = ty
dqop/dz = 0                                         (no energy loss in the field: section 2.10)
dt/dz   = (ds/dz) / (beta c) = sigma * |v| * sqrt(1 + (m/|q|)^2 (q/p)^2) / c
```

where m and |q| are the mass and the absolute charge of the particle hypothesis (section 2.1), and

```
1/beta = E/p = sqrt(1 + m^2/p^2),    p = |q| / |q/p|    =>    1/beta = sqrt(1 + m^2 (q/p)^2 / q^2)
```

These six derivatives form the right-hand side phi(x, z) = dx(z)/dz.

**Where the charge enters.** The curvature terms dtx/dz and dty/dz depend on q/p only, so they are valid for any
charge; the particle hypothesis enters only the time of flight, through the ratio m/|q|: an alpha (|q| = 2) has the
time of flight of a unit charge of mass m/2 with the same q/p. For a straight track (q/p = 0) 1/beta = 1 and the
hypothesis has no effect: dt/dz = sigma |v| / c.

**Runge-Kutta integration.** With the state vector x(z) and the right-hand side phi(x, z) above, each step of length
step (|step| <= `max_step`, the interval being divided into equal steps) is the classical fourth-order Runge-Kutta
(reference [3]), with phi_i the right-hand side at stage i:

```
phi_1 = phi(x(z), z)
phi_2 = phi(x(z) + step/2 phi_1, z + step/2)
phi_3 = phi(x(z) + step/2 phi_2, z + step/2)
phi_4 = phi(x(z) + step phi_3,   z + step)
x(z + step) = x(z) + step/6 (phi_1 + 2 phi_2 + 2 phi_3 + phi_4)
```

The field B_i of each stage is read through the `sand::field_probe` at the position (x, y) of the stage state and its
z, so there are four field queries per step. The two middle stages are at different positions (they differ by order step^2), so reading the
field at both is what makes the scheme a true fourth-order Runge-Kutta also in a non-uniform field: with the field of
stage 2 reused for stage 3 the error would decrease only as step^2 (the test `fourth_order_in_non_uniform_field`
checks the order). For a uniform field the two are identical. A negative step propagates towards smaller z.

**Time of flight and path length.** The time t is integrated with the other components, so `propagate()` returns
the time on the target plane for the particle hypothesis. The path length is accumulated with the trapezoidal rule on
ds/dz over each step:

```
path_length += |step| * (|v(z)| + |v(z + step)|) / 2
```

It is exact for a straight track. It is returned in `propagation_result::path_length` and is not used by the library:
the material step takes the path in each layer from its thickness and the slopes (section 2.10).

**Implementation.** `propagator.hpp`, `propagator.cpp`: `propagate()` does the Runge-Kutta loop and returns a
`propagation_result` (`out`, `F`, `path_length`), or nothing if the track becomes too steep (|tx| or |ty| above
`max_slope`); `detail::derivatives()` computes phi (output `f`) and A, with m/|q| in the local `mq`. `propagate()`
throws `std::invalid_argument` if `max_step` or `max_slope` is not positive (section 3.2). The comparison with the
edep-sim truth is in section 5.2.

**Approximations.** The field propagation has no material. The overload with a `sand::material_probe` applies the mean
energy loss to q/p at the centre of each layer crossed, between field propagations (section 2.10).

### 2.3 Propagation matrix F

**Definition.** F_k = df_k/dx is the 6 x 6 Jacobian of the state on plane k with respect to the state on plane
k - 1, the transport Jacobian. It carries the covariance from one plane to the next and links the planes in the
smoother.

**Formula and derivation.** The Jacobian `F = d x(z1) / d x(z0)` satisfies

```
dF/dz = A(x(z), z) F,    F(z0) = I,    A = dphi/dx
```

and is integrated with the same Runge-Kutta stages (section 2.2), using the A_i of each stage (computed with the field
B_i of that stage); J_i is stage i of the Jacobian:

```
J_1 = A_1 F
J_2 = A_2 (F + step/2 J_1)
J_3 = A_3 (F + step/2 J_2)
J_4 = A_4 (F + step J_3)
F(z + step) = F + step/6 (J_1 + 2 J_2 + 2 J_3 + J_4)
```

**Elements of A.** A = dphi/dx is computed analytically. With |v| = sqrt(1 + tx^2 + ty^2), the field terms

```
a_x = tx ty Bx - (1 + tx^2) By + ty Bz
a_y = (1 + ty^2) Bx - tx ty By - tx Bz
```

and the components of phi (section 2.2)

```
phi_tx = sigma kappa (q/p) |v| a_x
phi_ty = sigma kappa (q/p) |v| a_y
phi_t  = sigma |v| sqrt(1 + (m/|q|)^2 (q/p)^2) / c
```

using d|v|/dtx = tx / |v|, d|v|/dty = ty / |v|, and the derivatives of a_x and a_y with respect to the slopes, the
non-zero elements are

```
dphi_x/dtx  = 1
dphi_y/dty  = 1

dphi_tx/dtx    = sigma kappa (q/p) [ (tx/|v|) a_x + |v| (ty Bx - 2 tx By) ]
dphi_tx/dty    = sigma kappa (q/p) [ (ty/|v|) a_x + |v| (tx Bx + Bz) ]
dphi_tx/d(q/p) = sigma kappa |v| a_x

dphi_ty/dtx    = sigma kappa (q/p) [ (tx/|v|) a_y + |v| (-ty By - Bz) ]
dphi_ty/dty    = sigma kappa (q/p) [ (ty/|v|) a_y + |v| (2 ty Bx - tx By) ]
dphi_ty/d(q/p) = sigma kappa |v| a_y

dphi_t/dtx     = sigma (tx/|v|) sqrt(1 + (m/|q|)^2 (q/p)^2) / c
dphi_t/dty     = sigma (ty/|v|) sqrt(1 + (m/|q|)^2 (q/p)^2) / c
dphi_t/d(q/p)  = sigma |v| (m/|q|)^2 (q/p) / (c sqrt(1 + (m/|q|)^2 (q/p)^2))
```

All the other elements are zero: q/p is constant in the field, so its row is zero, and phi does not depend on x, y and
t once the field gradients are neglected, so their columns are zero. Through material, F also contains the Jacobian of
each layer (section 2.10). In the code, `ax`, `ay` are a_x, a_y, `nv`
is |v|, `kq` is sigma kappa (q/p) and `g` is the square root; the terms in parentheses are `dax_dtx`, `dax_dty`,
`day_dtx`, `day_dty`.

F transports the covariance as in step 1 of section 1.

**Implementation.** `propagate()` integrates F together with the state and returns it in `propagation_result::F`;
the transported covariance is `propagation_result::out.cov`. `A` is computed analytically by `detail::derivatives()`.
The caller keeps F in `filter_step::F` for the smoother. The pulls of the toy fits (section 5.3) check the transported
covariance as a whole.

**Approximations.** The field is read at every stage, but its derivatives with respect to the position (the field
gradients) are neglected in A, which is exact for a uniform field.

### 2.4 Process noise matrix Q

**Definition.** Q_k is the 6 x 6 covariance added to the predicted state on plane k for the material crossed from
plane k - 1. It is the multiple scattering in the layers of the material (section 2.10). Scattering spreads
the slopes, and through them the positions on the following planes. Without material, or with the field-only
`propagate()`, Q_k = 0.

**Formula.** In a layer of radiation length X0, crossed over the path Delta s = Delta z |v| (appendix A), the rms of the
projected scattering angle is the Highland formula (reference [4]):

```
theta0 = 13.6 MeV / (beta p) * |q| * sqrt(Delta s / X0) * [ 1 + 0.038 ln( Delta s q^2 / (X0 beta^2) ) ]
```

with p = |q| / |q/p| and beta = p / E for the particle hypothesis (section 2.1). The two projected angles are
independent, each with rms theta0. On the slopes they give the noise of a thin scatterer:

```
Q(tx, tx) = theta0^2 (1 + tx^2) |v|^2
Q(ty, ty) = theta0^2 (1 + ty^2) |v|^2
Q(tx, ty) = theta0^2 tx ty |v|^2
```

All the other elements are zero. The noise of a layer is added after the layer and transported to the target plane by
the field propagation that follows (section 2.10).

**Implementation.** `material.hpp`, `material.cpp`: `highland_theta0(p, hyp, length, x0)` gives theta0 and
`scattering_noise(theta0, tx, ty)` the matrix. `material_step()` evaluates them at the centre of the layer with the
midpoint momentum (section 2.10). The empirical constants are `s_highland_e0` (13.6 MeV) and
`s_highland_log_coefficient` (0.038). theta0 is set to zero where the bracket is negative (Delta s / X0 below about
4e-12).

**Approximations.**

- thin layer: the scattering is a change of the slopes at the centre of the layer. The displacement inside the layer
  is neglected;
- theta0 is computed with the momentum in the middle of the layer, after half of the energy loss;
- the logarithmic term is computed per layer. For many thin layers in sequence, the sum of the variances is smaller
  than the variance of the whole thickness, because the logarithm uses the thin Delta s / X0 of each layer;
- Q has only the slope elements. Energy-loss fluctuations (straggling) are not included, so q/p gets no noise;
- the Highland formula is accurate to 11% or better for 1e-3 < Delta s / X0 < 100 (reference [4]).

### 2.5 Measurement prediction h

**Definition.** The measurement prediction h_k gives the value that the wire of plane k should measure for a given
state on its plane. Two models are provided (header `measurement.hpp`):

- `wire_time`: the TDC time, used in the final fit;
- `wire_position`: the coordinate of the track across the wire, used in track finding.

Both need the state on the wire plane (`state.z == wire.z()`) and return a `prediction`: the predicted value and its
derivative row `H` = d(value)/d(state) (section 2.6).

**Two measurement models.** The two models measure different quantities of the same wire hit (formulas below):

| | `wire_time` | `wire_position` |
|-|-------------|-----------------|
| Measured value | the TDC time of the digit | 0: the track passes on the wire |
| Prediction | t_{TDC} = t + L / v_w + side * d / v_d + t0_offset | n . Delta |
| Units of the residual | ns | mm |
| Variance V (section 2.7) | sigma_t^2, with sigma_t = `time_resolution` | flat over the cell |
| Needs the track time | yes: t enters the prediction | no |
| Used in | final fit | track finding |

`update()` (section 2.8) uses only the measured value, the prediction h with its row H, and V. The gain
K = C H^T / S converts the units of the measurement (ns or mm) into those of the parameters, so the same `update()`
serves both models.

*Why the raw TDC time is the measurement.* An alternative is to convert the TDC time into a distance from the wire (a
drift radius) before the fit, and to fit the radii. The conversion needs the track time, to subtract it from the TDC
time, and the position along the wire, to subtract the propagation time of the signal L / v_w. Neither is known in
advance in the spill (section 2.1). In the `wire_time` model they are the state parameter t and the quantity L
computed from the state, so the fit estimates them together with the trajectory instead of taking them from outside.

*Linear and non-linear model.* `wire_position` is exactly linear in the state, n . Delta = nx (x - W0x) + ny (y - W0y):
its H is exact for any state, and the update with it is a true linear Kalman filter, with no linearisation error.
`wire_time` is non-linear in the slopes (through rho and the product t_n t_u in d and L) and is linearised around the
predicted state: the update with it is an extended Kalman filter (section 2.8).

**Wire geometry.** A wire is described by `wire_geometry`, built from its two ends in the global frame: `head` is the
readout end W0 and `tail` the far end. The models assume that the wire lies in a plane of constant z, so the
constructor checks it: it throws `std::invalid_argument` if `|head.z - tail.z|` exceeds `s_wire_plane_tolerance` =
1 μm (`1 * CLHEP::micrometer`), or if the wire has zero length. The tolerance is a geometric sanity check (the
geometry describes wires in planes of constant z, up to rounding), not a physics or configuration value. Any number
of views and any stereo angle are handled in the same way.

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

the form used for the derivatives (section 2.6). The denominator rho^2 = 1 + t_n^2 is at least 1.

**TDC time model (`wire_time`).** The TDC time is predicted as

```
t_{TDC} = t + L / v_w + side * d / v_d + t0_offset
```

with t the track time on the wire plane, v_w the signal speed along the wire, v_d the drift velocity and t0_offset a
fixed electronics offset (all from `reco_calibration`).

**Why side * d.** The drift time is |d| / v_d whichever side the track passes, but |d| is not differentiable at d = 0,
and the Kalman update needs the derivative. The model therefore uses side * d, with the left-right hypothesis `side`
(+1 or -1) fixed during the update:

- with the right hypothesis (side = sign of d) the term equals |d| / v_d;
- with the wrong hypothesis it predicts a negative drift time, and the residual is about 2 |d| / v_d: large far from
  the wire, where the deterministic annealing filter (section 2.11) gives the wrong hypothesis a low weight, and
  comparable with the time resolution sigma_t close to it, where the two hypotheses predict nearly the same time and
  cannot be told apart.

The model is smooth across the wire for each hypothesis, which is what the annealing needs.

**Coordinate model (`wire_position`).** The signed coordinate of the track across the wire, on the wire plane:

```
value = n . Delta,    H = (nx, ny, 0, 0, 0, 0)
```

Used in track finding, with the wire position as measurement (value 0) and a flat error (section 2.7).

**Implementation.** `measurement.hpp`, `measurement.cpp`: `wire_geometry`, `reco_calibration`, `prediction`,
`wire_time()`, `wire_position()`; `detail::wire_distance()` computes d and L. `session::wire_time()` calls
`wire_time()` with the calibration of the session.

**Approximations.** The track is a straight line near the wire plane (the curvature over a drift cell is negligible);
the drift is linear in the distance (constant drift velocity); the time of flight from the plane to the closest
approach point is neglected.

### 2.6 Projection matrix H

**Definition.** H_k = dh_k/dx is the 1 x 6 derivative row of the measurement model with respect to the state on the
wire plane: it projects a change of the state onto a change of the predicted measurement. It is returned with the
predicted value in `prediction::H`.

**Formula and derivation.** H is computed analytically from the side-fixed model of section 2.5. With Delta, t_u and
t_n as in section 2.5, a = u . Delta, b = n . Delta and rho = sqrt(1 + t_n^2):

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

For `wire_position` the row is H = (nx, ny, 0, 0, 0, 0) (section 2.5).

**Implementation.** `wire_time()` and `wire_position()` in `measurement.cpp` fill `prediction::H` (`row_t`, a
6-vector used as a row).

**Approximations.** Those of the model (section 2.5): H is exact for the side-fixed straight-line model; the side is
not a differentiable parameter and stays fixed.

### 2.7 Measurement noise V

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

**Implementation.** `reco_calibration::time_resolution`, configured in the engine (section 3.2); the caller passes
`cal.time_resolution * cal.time_resolution` as the `variance` argument of `update()` (section 3.3). The pulls of the
toy fits (section 5.3), which smear the TDC time with sigma_t and fit with V = sigma_t^2, check it.

**Approximations.** sigma_t is the same for every wire and does not depend on the distance from the wire.

### 2.8 Gain K and update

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
less. It is the hook for the deterministic annealing filter (section 2.11), where each wire side enters with its own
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
of their equivalence with the Joseph form are in appendix B.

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
the toy fits (section 5.3) check the update.

**Approximations.** The measurement model is linearised around x_{k|k-1} (extended Kalman filter): the update is
exact for a linear model, such as `wire_position`, and for the non-linear `wire_time` the residual after the update is
first order (section 2.5, "Two measurement models").

### 2.9 Smoother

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
the local `dC`, and the smoothed covariance is symmetrised with `detail::symmetrize()`, as in the update (section
2.8). The function returns nothing if a predicted covariance cannot be inverted. The smoothed pulls on the first plane
of the toy fits (section 5.3) check it.

**Approximations.** Those of the filter: the smoother uses the Jacobians of the forward pass, linearised around the
filtered states.

### 2.10 Material effects

**Definition.** The material is a sequence of thin layers perpendicular to z. The overload
`propagate(state, z_target, hyp, probe, material, config)` crosses the layers between the two planes. At the centre of
each layer the mean energy loss changes q/p, and multiple scattering adds the noise Q of section 2.4.
`session::propagate(state, z_target, hyp, material)` calls it with the probe and the settings of the session.

**Layers.** The types of the material are in the material component, `src/data/common/material`
([README](../src/data/common/material/README.md)), library `sand_material`, which the core links; the core has no
material types of its own. A layer is a `sand::material_layer` (`material/material_properties.hpp`):

| Member | Meaning | Unit |
|--------|---------|------|
| `z` | centre of the layer | mm |
| `thickness` | Delta z | mm |
| `material` | properties of the material, `sand::material_properties` (below) | |

and its material a `sand::material_properties`:

| Member | Meaning | Unit |
|--------|---------|------|
| `name` | name of the material (in the geometry) | |
| `density` | rho | g/cm3 |
| `radiation_length` | X0 | mm |
| `z_over_a` | <Z/A> | mol/g |
| `mean_excitation` | I | MeV |
| `sternheimer` | density effect parameters, `sand::density_effect` | |

The density and <Z/A> keep the units of the PDG tables (reference [7]). This is an exception to section 0.2: their
CLHEP internal values are not readable numbers (`CLHEP::g` is about 6.2e21 MeV ns^2/mm^2). Only their product enters
dE/dx, where the mass unit cancels. `sand::density_effect{}` (all zero, `c_bar` = 0) means no density effect
correction. It is an explicit choice of whoever builds the layer. A layer is data, not configuration. In a job the
properties of the materials of the geometry come from `sand::material_table` (I and the Sternheimer parameters that
Geant4 used in the simulation, computed from the composition of each material; see the README of the component); the
core does not use it.

**Material budget and probe.** `sand::material_budget` is the source of the layers, shared by its callers and
immutable; each caller keeps a `sand::material_probe` bound to it, as it keeps a `sand::field_probe` for the field. The
probe holds the lookup state of the caller (made by `material_budget::make_lookup_state()`): an implementation that
walks the geometry will keep its navigator there, while for a fixed list of layers the probe simply forwards the
query. `material_probe::crossed_layers(position, tx, ty, direction, z_target)` returns the layers crossed, ordered
from `position.z()` towards z_target. The material does not know the state of the fit: the propagator passes the
position (x, y, z), the slopes and the direction sigma of the state, which an implementation that steps through the
geometry needs. `sand::fixed_material_budget` is a fixed list of layers, independent of x, y and of the slopes, with
no lookup state, used by the tests. The rules on threads and lifetime of the probe are those of `sand::field_probe`:
one per caller and per thread, not outliving the budget; an unbound probe throws.

**Material of the tracker stations.** `station_material_budget` (`station_material.hpp`, engine layer) is the material
of the engine with `"material_model" : { "type" : "stations" }` (section 3.2). It is built once from the layers of
every station of `geoinfo::tracker_info` (`docs/geoinfo_tracker_materials.md`) and the properties of
`sand::material_table`: each layer becomes a `sand::material_layer` with

```
z         = (z_min + z_max) / 2
thickness = z_max - z_min
material  = sand::material_table::at(material name of the layer)
```

taken as they are (the table and the layers agree on units). The layers of all stations are kept in one list sorted
by z; `crossed_layers()` finds those of an interval by binary search on the centres and applies the interval rule
below. A layer is a thin scatterer at its centre, so a layer whose slab contains an end of the interval is crossed
whole if its centre is in the interval, and not at all otherwise. Only z, the direction and z_target are used: the
layers cover the whole plane, also outside the transverse extent of the station. The construction stops the job for
a material that is not in the table (the message names it), a layer without thickness, or a radiation length that
differs from that of the table for the same material (both come from the same `TGeoMaterial`, so a difference means
two different geometries). The budget has no lookup state and is immutable: one object serves every probe and thread.

- The gaps between stations are not described: `tracker_info` samples the material inside the station boxes only, so
  there is no layer between two stations (nor before the first or after the last). Describing them is outside this
  budget.
- The layers are those of `tracker_info`, not merged or simplified: 645 in the drift chambers of the test geometry,
  about 230 per STT radiator station. See section 5.2 for the cost.

**Interval of the layers.** With lo and hi the smaller and the larger of the two planes, a layer is crossed if its
centre is in

```
(lo, hi]    for sigma = +1
[lo, hi)    for sigma = -1
```

(`sand::layer_in_interval()`). A layer on a plane belongs to the segment that reaches the plane along the motion, so a state
on a plane is always downstream of the material on it. Along the motion (forward filter) a layer on the starting plane
is excluded and one on the target plane included. Against the motion (backward fit, smoother) it is the other way
round. A propagation and its reverse cross the same layers, and no layer is counted twice.

**Algorithm.** For each layer, in order: field propagation to the centre of the layer (section 2.2), then
`material_step()`. After the last layer, field propagation to z_target. With F_f the Jacobian of a field step and F_m
the one of a material step:

```
C <- F_m (F_f C F_f^T) F_m^T + Q                 at each layer
F  = F_f,last F_m,n F_f,n ... F_m,1 F_f,1
```

F has no noise. It is the derivative of the propagated state, which the smoother needs (section 2.9). The noise is in
the predicted covariance that the filter stores. With no layer crossed the result is the one of the field-only
`propagate()`, bit for bit. The function returns nothing if the particle stops in a layer.

**Energy loss.** The mean energy loss is the Bethe-Bloch formula with the density effect correction (reference [4]):

```
dE/dx = K q^2 <Z/A> rho / beta^2 * [ 1/2 ln(2 me beta^2 gamma^2 Tmax / I^2) - beta^2 - delta/2 ]
Tmax  = 2 me beta^2 gamma^2 / (1 + 2 gamma me/m + (me/m)^2)
K     = 4 pi N_A r_e^2 me c^2
```

with m and |q| of the particle hypothesis. K is `s_bethe_k`, derived from `CLHEP::Avogadro`,
`CLHEP::classic_electr_radius` and `CLHEP::electron_mass_c2`. In library units it is in MeV mm^2/mol, and
K <Z/A> rho / `CLHEP::cm3` is in MeV/mm. me is `CLHEP::electron_mass_c2`.

The density effect is the Sternheimer parametrisation (reference [6]), with X = log10(beta gamma) and the parameters
of the material:

```
delta = 2 ln(10) X - C                        X >= x1
      = 2 ln(10) X - C + a (x1 - X)^k         x0 <= X < x1
      = delta0 10^(2 (X - x0))                X < x0      (zero for insulators)
```

With the PDG parameters of graphite, dE/dx agrees with the ionisation column of the PDG muon table within 0.05% at
290-390 MeV/c. Without them it is too large by about 4% at 300 MeV/c, 10% at 1 GeV/c and 15% at 3 GeV/c for a muon in
graphite.

**Direction of the loss.** `energy_loss_sign(direction, z_from, z_to)` is eta = +1 if the propagation goes along the
motion, sign(z_to - z_from) = sigma, and -1 otherwise. The particle loses energy along the motion. Against the motion
(backward fit, smoother) it gains back the energy it lost.

**Material step.** `material_step(par, layer, hyp, eta)`. The momentum is p0 = |q| / |q/p| and E0 = sqrt(p0^2 + m^2).
The energy after the layer solves the implicit midpoint equation

```
E1 = E0 - eta Delta s dE/dx(Em),    Em = (E0 + E1) / 2
```

by fixed-point iteration. The scheme is symmetric: losing and then gaining the energy in the same layer gives back E0
to the precision of the iteration, so a forward and a backward propagation are inverse to each other. The new q/p is
sign(q) |q| / p1. theta0 (section 2.4) uses the momentum at Em. The time is not changed by the step. A straight track
(q/p = 0) is unchanged and gets no noise.

**Charge.** |q| enters three times: in the momentum p = |q| / |q/p|, as the factor |q| of Highland (q^2 in its
logarithm) and as the factor q^2 of Bethe-Bloch.

**Jacobian of the step.** The identity, except the q/p row. With f = dE/dx(Em) and f' = df/dE, taken by central
differences (step 1e-4 of the kinetic energy at Em):

```
dE1/dE0         = (1 - eta Delta s f'/2) / (1 + eta Delta s f'/2)
dE1/d(Delta s)  = -eta f / (1 + eta Delta s f'/2)
d(q/p)/dE       = -q E / p^3                          (q signed)
d(Delta s)/dtx  = Delta z tx / |v|,    d(Delta s)/dty = Delta z ty / |v|
```

so that

```
d(q/p)_1 / d(q/p)_0 = (E1 p0^3) / (E0 p1^3) dE1/dE0          (|q| cancels)
d(q/p)_1 / dtx      = d(q/p)/dE (at E1) dE1/d(Delta s) Delta z tx / |v|
d(q/p)_1 / dty      = d(q/p)/dE (at E1) dE1/d(Delta s) Delta z ty / |v|
```

The noise is not differentiated.

**Implementation.** `material.hpp`, `material.cpp`: `layer_path_length()`, `highland_theta0()`, `scattering_noise()`,
`density_effect_delta()`, `bethe_bloch()`, `energy_loss_sign()` and `material_step()`, which take a
`sand::material_layer`, and the constants `s_bethe_k` and `s_highland_*`; the output of `material_step()` is
`material_effects` (`par`, `F`, `noise`, `energy_change`). The overload of `propagate()` is in `propagator.cpp`, the
one of `session::propagate()` in `session.cpp`. `material_step()` throws `std::invalid_argument` for an invalid
hypothesis, as `propagate()`.

**Approximations.**

- thin layers: energy loss and scattering at the centre of the layer, with the slopes there. The path in the layer is
  straight, Delta s = Delta z |v|;
- mean energy loss only, with no straggling;
- Bethe-Bloch without shell corrections and higher-order terms. The PDG parameters of delta are fitted separately in
  each range of X, so delta has a small step at X = x0 for conductors (about 0.01 in graphite, 0.1% of dE/dx near
  beta gamma = 1);
- below the validity range of the formula the bracket can be negative. A non-positive dE/dx is a stopped particle.

### 2.11 Deterministic annealing filter

**Definition.** `daf_fit()` fits a track when the assignment of the measurements is ambiguous: the two sides of each
wire, and other digits on the same plane. It is the deterministic annealing filter (DAF) of reference [5]: the filter
and smoother of sections 2.8 and 2.9, iterated with weights on the competing measurements. The weights are annealed
from a high temperature down to T = 1, and the measurement variance is annealed with them. `session::fit()` calls it
with the probe and the settings of the session (section 3.1).

**The seed must give the track time to a few ns.** The time is a parameter of the fit. While the sides are not known,
it is nearly degenerate with the drift distances: see "Seed requirements" below.

**Track, sites and candidates.** Header `track.hpp`. The fit works on a `kalman::track` (section 3.1). Its input is
the particle hypothesis and a list of `site`s, ordered along the motion of the particle: z increasing for
`direction = +1`, decreasing for `direction = -1`. A site is a wire plane (`z`) with its `measurement_candidate`s.
Each candidate is a wire, a measured TDC time and a side (+1 or -1), plus an opaque `id` that the fit does not use
(for example the index of the digit). A wire digit gives two candidates, one per side. Other digits on the same plane
are more candidates. The wires of a site must lie on its plane, within 1 μm. The reconstruction module builds the
sites from the digits. That, the track finder and the competition of several tracks for the same digits are outside
the library.

The particle hypothesis is the one of the track (`track::hypothesis`). It enters every propagation of the fit: time of
flight, energy loss and multiple scattering (sections 2.2 and 2.10).

**Weights.** With V = sigma_t^2 (`time_resolution`, section 2.7) and r_i the residual of `wire_time` for candidate i
on the smoothed state of the previous pass:

```
chi2_i = r_i^2 / (T V)
phi_i  = exp(-chi2_i / 2)
w_i    = phi_i / (sum_j phi_j + exp(-chi2_cut / (2T)))
```

The sum runs over the candidates of the same site. The cutoff term is the weight left to "none of them": a single
candidate at r^2 / V = chi2_cut gets weight 1/2 at any temperature. `daf_weights()` computes the weights with a common
scale factor, so that candidates far above the cutoff get weight 0 instead of 0 / 0. A non-finite chi2 gets weight 0.

**Passes.** One pass for each temperature T of the schedule (`temperatures`):

1. weights at T from the smoothed states of the previous pass. The first pass uses the initial weights (see below);
2. forward filter: propagate site by site, with the material. At each site, update with every candidate whose weight
   is above `min_weight`, one after the other, with `update(..., weight)` and variance T V, that is T V / w (section
   2.8). With `anneal_variance = false` the variance is V / w at every temperature; the weights are the same;
3. Rauch-Tung-Striebel smoother over the pass (section 2.9).

After the schedule, passes at T = 1 are repeated until the weights computed from the last pass differ from those it
used by no more than `convergence_threshold`, or `max_iterations` extra passes are done. `converged` says which.

**Schedule.** The schedule of the tests and of the example configuration is {81, 81, 9, 4, 1, 1}. The first
temperature is repeated: the first pass uses the initial weights, not weights computed at 81 from a track. Without the
second pass at 81 the toy loses 0.5-2% of left-right efficiency with a 1 mm, 2 ns seed, and 17-30% with a 5 mm, 10 ns
seed (section 5.4). With the variance annealed, the first passes are soft
fits through the wire positions: sigma = 9 x 3.5 ns at T = 81, about 1.6 mm in drift distance. The following
temperatures sharpen them. Without the variance annealing the first pass forces the track onto the wires (see "Seed
requirements").

**Initial weights.** `initial_weights`:

- `equal` gives 1/n to the n candidates of each site. Every site starts with the information of one measurement: 0.5
  and 0.5 for the two sides of a wire;
- `prediction` propagates the seed to each site without updates and computes the weights at the first temperature
  with r_i^2 / (T V + H C H^T), C the covariance of the prediction. Sites far from the seed get nearly equal weights.

In the toy, `prediction` gives the same left-right efficiency as `equal` with a 5 mm, 10 ns seed, and 2-2.6% less
with a 1 mm, 2 ns seed (section 5.4). The tests use `equal`.

**Final pass.** Then one more forward filter and smoother at T = 1, with the converged weights fixed and the
covariance of the seed multiplied by `final_prior_scale` (10^4 in the tests). The states, residuals, chi2 and ndf of
the result come from this pass. The reason: in the reconstruction the track finder builds the seed from the same
digits that the fit uses, so the seed is not an independent measurement. Keeping its covariance would count those
digits twice. The covariance of the result would be too small, and chi2/ndf would be above 1: about
sum w / (sum w - 6), 1.23-1.25 in the toy (section 5.4). Inflating it keeps the seed only as the starting point of the linearisation,
which in the final pass is the converged track anyway, and chi2 has mean ndf. With `final_prior_scale = 1` there is
no final pass. The result is the last pass of the annealing, with the seed counted as a measurement. Use it when the
seed is independent of the digits, for example a vertex or a track from another detector.

**Result.** `daf_result`, the member `fit` of the track. It holds the smoothed state on each site, the weight of each
candidate (`weights[site][candidate]`) and its residual on the smoothed state (`residuals[site][candidate]`, in ns),
the sites skipped in the last pass, the number of passes (final pass included), the convergence flag, and:

```
chi2          = sum_i w_i r_i^2 / (V + H C H^T)     candidates used in the final pass (or the last pass)
ndf           = sum_i w_i - 6                       all the weights minus the six track parameters
smoothed_chi2 = sum_i w_i r_i^2 / V                 smoothed residuals
```

In chi2, r_i and C are the residual and the covariance before the update of that candidate, and V is not scaled by
the temperature. smoothed_chi2 is smaller, about 0.8 ndf: the smoothed track follows part of the scattering. The
values of chi2/ndf in the toy are in section 5.4.

**Outcome.** `daf_fit()` and `session::fit()` return a `daf_outcome`: a `daf_status` and a `reason`, which gives the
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

**Settings.** `daf_config`, from the `"daf"` key of the engine (section 3.2). It has no default values. `check()`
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

**Implementation.** `daf.hpp`, `daf.cpp`: `daf_fit()`, `daf_weights()`, `check()`. One pass is `run_pass()`, the
initial weights from the prediction `prediction_weights()`, the weights from the residuals `weights_from_residuals()`.
The propagations are the material overload of `propagate()` (section 2.10), with the probe and the material given to
`daf_fit()`. `track.hpp`: `measurement_candidate`, `site`, `daf_result`, `track`.

**Linearisation.** In the first pass the propagation and the measurements are linearised at the predicted state, as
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

**Seed requirements.** With unknown sides, the two sides of a wire at similar weights act together as a measurement
of the time at the wire (t + L / v_w = t_{TDC}, late by the drift time) and of a track through the wire (d = 0). A
shift of the track time moves all the drift distances together. If the seed leaves the time free by more than a few
ns, the annealing can settle on a late time, with the track pulled towards the wires and the sides wrong. The position
of the seed matters much less. In the toy (section 5.4), the fraction of sites beyond 0.5 mm where the true side gets
weight above 0.5 is 76-85% with a 10 mm, 20 ns seed, 95-99% with 10 ns on the time, and 98.7-99.9% with 5 ns or less.
With the true side given, the same fit reaches 99.8%: a true hit with a 3 sigma fluctuation has its chi2 above the
cutoff, and weight below 0.5 by construction. The variance annealing matters with a loose seed: without it, a 5 mm,
10 ns seed gives 72-82%; with a 1 mm, 2 ns seed it makes no difference. The track finder must therefore give the time
to about 2-5 ns: from the ECAL, or from a fit of the drift times of the seed hits with their sides.

**Approximations and known limitations.**

- the measurements and the propagation are linearised around the track of the previous pass, as above;
- sites close to the wire, where the two sides keep similar weights, pull the time late by about |d| / v_d: the time
  pull has a mean of +0.1 to +0.3 (0.1-0.2 ns) with a seed time within 2 ns (section 5.4);
- with small stereo angles, x is measured through the stereo views only. Flipping the sides in a few u and v planes
  and moving x is a nearby local minimum. A few tracks in a thousand end in one; they give the tails of the y and ty
  pulls (0.4-0.8% beyond 5);
- the covariance of the result does not include the uncertainty of the assignment;
- a digit far outside the drift window (hundreds of ns) on a site with few candidates distorts the first pass, which
  gives it weight 1/n. The module that builds the sites should not offer such digits;
- with a loose seed (5 mm, 10 ns) and without the variance annealing, or with `prediction` weights, a few fits in 500
  fail after 12-17 passes with a smoothed covariance that is not positive definite (section 5.4).

## 3. Engine and session

### 3.1 Engine and session

The seeder, the combinatorial track finder, the fit and smoother and the vertex fit all need the same magnetic field,
reconstruction calibration and propagation settings. Two objects hold them: the engine and the session. A third, the
track, is what the session fits.

**Engine.** Header `engine.hpp`, target `sand_tracker_kalman_engine`. `sand::tracker::kalman::engine` is a global,
unique complex data object: configured once per job, and every module sees the same instance. It owns the
configuration (`calibration()`, `propagator_settings()`, `daf_settings()`) and a pointer to the field of
`sand::geoinfo`, which it gets from the context in its constructor. It has no field of its own. If `sand::geoinfo` has
no field, the construction fails with a message that says to configure its `"field_model"` key.

The engine also owns the material description chosen by its `"material_model"` key (section 3.2), built at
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

The overloads `propagate(state, z_target, hyp, material)` and `fit(track, seed, material)` take a
`sand::material_probe` given by the caller (section 2.10) and ignore the material of the session: the tests and the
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
module that fits converts it to its own output type (`tracker::track`, in a later merge request). Its members:

| Member | Input or result | Content |
|--------|-----------------|---------|
| `hypothesis` | input | particle hypothesis, `particle_hypothesis` (mass and \|q\|, section 2.1) |
| `sites` | input | sites with their competing candidates, ordered along the motion (section 2.11) |
| `fit` | result | `daf_result`: smoothed states, weights, residuals, skipped sites, chi2, smoothed chi2, ndf, passes, convergence |

The particle hypothesis is in the track, not in the session: one session fits tracks with different hypotheses.

`session::fit(track, seed)` runs the deterministic annealing filter (section 2.11) on the track, with the probes,
the calibration, the propagation settings and the DAF settings of the session. It is not `const`, because the probes
keep lookup state. The seed is the starting state with its covariance. `fit(track, seed, material)` does the same with
the material given by the caller. It returns a `daf_outcome`. `track.fit` is valid only if the outcome is `ok()`, and
each fit overwrites it.

The operations that use neither the field nor the calibration stay free functions: `wire_position()`, `update()`,
`smooth()`. The free `propagate()`, `wire_time()` and `daf_fit()` stay available with explicit arguments.

Since the library is compiled once, every module runs the same code, instead of its own copy of header-only functions
(which could give slightly different numerical results).

### 3.2 Configuration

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
| `calibration.time_resolution` | `double`   | ns    | Total resolution sigma_t on the measured time (section 2.7).      |
| `calibration.t0_offset`       | `double`   | ns    | Fixed electronics offset.                                         |
| `propagator.max_step`         | `double`   | mm    | Maximum Runge-Kutta step.                                         |
| `propagator.max_slope`        | `double`   |       | Propagation fails if \|tx\| or \|ty\| exceed it.                    |
| `daf.temperatures`            | `double[]` |       | Annealing schedule, one pass per temperature (section 2.11).      |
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
| `"stations"` | the layers of the tracker stations, `station_material_budget` (section 2.10) | `sand::material_table` in `"globals"` |
| `"none"` | no material: propagation in the field only | |

`"material_model"` accepts no other key than `"type"`. A missing `"material_model"`, a missing or unknown `"type"`,
or another key inside it is an error, with the messages of the other keys (`missing required key 'material_model'`,
`'material_model.type' must be "stations" or "none"`, `Unknown key '...' in the material_model configuration`). A
new type (a material that walks the ROOT geometry, section 4.2) is one more branch of `make_material_budget()` in
`engine.cpp`.

Velocities, resolution, step and slope must be positive. The temperatures, the cutoff, the convergence threshold and
the final prior scale must be positive, `max_iterations` a non-negative integer and `anneal_variance` a boolean. The
DAF settings must also pass `check()` (section 2.11): `min_weight` in [0, 1), `final_prior_scale` at least 1. The engine has no `"field"` key: the field is configured by
the `"field_model"` key of `sand::geoinfo` (`docs/geoinfo.md`), and a `"field"` key in the engine is an unknown key.

The parameters of `reco_calibration` (drift velocity, wire velocity, time resolution, time offset) are what the
reconstruction assumes. They are kept separate from the parameters of the digitization, even when they have the
same values.

**No defaults in the code.** The structs that carry the parameters (`reco_calibration`, `propagator_config`,
`daf_config`) have no default member values, `propagate()` has no default settings argument (it throws if `max_step` or `max_slope` is not
positive, as in a value-initialised `propagator_config`), and every key of the configuration is required: a missing
key is an error that names it (`missing required key 'calibration.drift_velocity'`), and unknown keys are rejected, so
a misspelt key is an error and not a silent default. Code that builds the structs directly (tests, standalone tools)
sets every member. The rule applies to configuration parameters, not to function arguments: the weight of `update()`
defaults to 1 (section 2.8). Physical constants come from CLHEP (section 0.2), masses and charges from the particle
table (`hypothesis_from_pdg`). The only fixed numbers are `s_wire_plane_tolerance` (section 2.5) and the empirical
constants of the Highland formula, `s_highland_e0` and `s_highland_log_coefficient` (section 2.4).

### 3.3 How a process uses it

A process links `sand_tracker_kalman_engine` in its CMakeLists, keeps a session as a member and makes it at the
first event. One step of a forward fit, as a reconstruction module would write it (steps 1 to 3 of section 1), and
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

// The whole track with the deterministic annealing filter (section 2.11)
track trk;
trk.hypothesis = hyp;
for (...) {                          // one site per wire plane, along the motion
  site s{w.z(), {}};
  s.candidates.push_back({w, tdc, +1, digit_index}); // both sides of the wire
  s.candidates.push_back({w, tdc, -1, digit_index});
  trk.sites.push_back(s);
}
state const seed = ...;              // from the track finder: parameters and covariance
auto const outcome = m_kf.fit(trk, seed);         // with the material of the engine
if (!outcome.ok()) {
  // outcome.status, outcome.reason; trk.fit is empty
}
// trk.fit.states: smoothed state on each site; trk.fit.weights[k][i]: weight of candidate i of site k;
// trk.fit.chi2, trk.fit.ndf
```

After the last plane, `smooth(steps)` gives the smoothed states (step 4). `fit()` does the loop, the update with
weights and the smoothing itself.

### 3.4 Public interface and namespace detail

Everything in `sand::tracker::kalman` is the public interface, used by the reconstruction modules.

The nested namespace `sand::tracker::kalman::detail` holds helpers that are not part of that interface:

- `detail::derivatives()`: right-hand side of the equations of motion and its Jacobian, used by `propagate()`;
- `detail::wire_distance()`: distance of closest approach and position along the wire, used by `wire_time()`;
- `detail::symmetrize()`: symmetric part (C + C^T) / 2 of a general matrix, used by `update()` and `smooth()` to store
  the new covariance (section 2.8).

Modules should not call them. They are declared in the headers, rather than hidden in the `.cpp` files, only because
the standalone tests check them directly against analytic results, finite differences and exact expectations.

## 4. Extensions

These parts of the track fit are planned but not part of this version; later merge requests fill them in place.

### 4.1 Deterministic annealing filter

The filter is in section 2.11. Planned: a reconstruction module that builds the sites from the digits, fits with
`session::fit()` and converts `kalman::track` to `tracker::track`. The competition of several tracks for the same
digits is not planned yet.

### 4.2 Material from the geometry

The material model is in section 2.10, its types in the material component
([src/data/common/material](../src/data/common/material/README.md)). The properties of the materials of the geometry
(density, X0, <Z/A> from the geometry, I and Sternheimer parameters from Geant4) are given by `sand::material_table`.
The material of the tracker stations, `station_material_budget`, is held by the engine (`"material_model"` type
`"stations"`), with its probe in each session. Planned: a `"geometry"` type, an implementation of
`sand::material_budget` that walks the ROOT geometry, with its navigator in the lookup state of the probe, which
would also describe the gaps between the stations.

### 4.3 Field map

The field already comes from `sand::geoinfo` (section 3.1). A non-uniform map will be another type of
`sand::magnetic_field`, read through the same `sand::field_probe`.

## 5. Tests and validation

### 5.1 Tests

All are run by ctest. The table lists them by the section they check.

- Core, `tests/standalone/kalman/`, executables `kalman_propagator`, `kalman_material`, `kalman_filter`,
  `kalman_session` and `kalman_daf`. They link only `sand_tracker_kalman`: no geometry, no particle table. The field is a
  `sand::uniform_field` (or, for `fourth_order_in_non_uniform_field`, a test class derived from `sand::magnetic_field`)
  read through a `sand::field_probe`. The material is a `sand::fixed_material_budget` of graphite layers, with the PDG
  properties and Sternheimer parameters of graphite, read through a `sand::material_probe` (both kept by the helper
  `fixed_material` of `kalman_test_helpers.hpp`). The hypotheses are built by hand in `kalman_test_helpers.hpp`
  (muon mass from the PDG 2024 review, proton from CLHEP, alpha from CODATA 2022), and so is the full `daf_config`
  of the tests (`standard_daf()`). The toy of `kalman_daf` (detector, tracks, seeds, statistics of a sample) is in
  `kalman_daf_toy.hpp`, shared with the manual study `daf_toy_study`.
- Engine layer, standalone, `tests/standalone/kalman_engine/`, executables `kalman_engine` and
  `kalman_engine_no_field`: the cases that stop a job (configuration errors, `sand::geoinfo` without a field), and in
  `kalman_engine` the material of the stations (`station_material_budget` and the `"stations"` material model). Each
  builds a ufw context with the test geometry of the image (drift chambers, 645 station layers); `kalman_engine` has
  `sand::material_table` in its globals.
- Engine layer in a job: the framework test `042_kalman_engine` (`tests/framework/042_kalman_engine.json`, module
  `sand::test::kalman_engine` in `042_modules/`), with `sand::geoinfo` (uniform 0.6 T along x), `sand::particle_table`
  with the light nuclei and the engine with the `"none"` material model. The session is a member of the module, kept across the events.
- Material types, `tests/standalone/material/`, executable `material_types` (links only `sand_material`): the
  interval of the layers, the fixed budget and the probes. `material_table` and the framework test
  `043_material_table` check `sand::material_table`; they are described in the README of the material component.

| Section | Test | Executable | What it checks |
|---------|------|------------|----------------|
| 2.1 | `check_hypotheses` | `042_kalman_engine` | `hypothesis_from_pdg` against `sand::particle_table`: mass, \|q\| = 1 for the charged leptons, pions, kaons and protons, the alpha of the extra table (\|q\| = 2, CODATA mass); exception for an unknown code and for neutral particles. |
| 2.1 | `hypothesis_is_checked` | `kalman_propagator` | `propagate()` rejects a particle hypothesis with \|q\| <= 0, negative mass or NaN. |
| 2.2 | `helix_in_uniform_field` | `kalman_propagator` | Helix in a uniform field against the analytic solution: radius R = p_{perp} / (kappa \|q\| B), time of flight with the muon mass. |
| 2.2 | `alpha_time_of_flight_and_momentum` | `kalman_propagator` | An alpha (\|q\| = 2) against the exact kinematics: radius, time of flight with 1/beta = sqrt(1 + m^2/p^2), momentum \|q\| / \|q/p\| (section 2.1), and the same time of flight as a unit charge of mass m/2. |
| 2.2 | `round_trip` | `kalman_propagator` | Propagation forward and back to the start plane. |
| 2.2 | `backward_moving_particle` | `kalman_propagator` | A particle moving towards smaller z (direction -1, section 2.1). |
| 2.2 | `fourth_order_in_non_uniform_field` | `kalman_propagator` | Fourth-order convergence in a non-uniform field (a test class derived from `sand::magnetic_field`): the error ratio when the step is halved is about 16; it is 4 if stage 3 reuses the field of stage 2. |
| 2.2 | `straight_track_time_independent_of_mass` | `kalman_propagator` | Straight track (q/p = 0, section 2.1) with a time of flight independent of the mass. |
| 2.2 | `settings_are_required` | `kalman_propagator` | Rejection of unset propagation settings (section 3.2). |
| 2.3 | `derivatives_vs_finite_differences` | `kalman_propagator` | Every element of A = dphi/dx against central differences of phi, on 200 random states (general field, both directions, muon, alpha and proton), and the zero elements exactly zero. |
| 2.3 | `jacobian_vs_finite_differences` | `kalman_propagator` | The integrated F against finite differences, in both directions. |
| 2.4 | `path_length_and_noise` | `kalman_material` | Delta s = Delta z \|v\| and the slope elements of Q; all the other elements exactly zero. |
| 2.4 | `highland` | `kalman_material` | theta0 of a 1 GeV/c muon through 1% of X0: 1.12e-3 within 1%. |
| 2.4, 2.10 | `alpha_charge` | `kalman_material` | An alpha (\|q\| = 2): Highland against the formula written out with \|q\| = 2 and 1; Bethe-Bloch 4 times the unit charge of the same mass and momentum, and against the formula written out with the PDG constants; `material_step()` with p = \|q\| / \|q/p\|: energy loss, new q/p and noise. |
| 2.4, 2.10 | `toy_pulls` | `kalman_material` | 2000 toy muons of 1 GeV/c through ten 4 mm graphite layers in 0.6 T, scattered at each layer with theta0: pulls of x, y, tx, ty at the end with means within 0.03 of 0 and widths between 0.95 and 1.00 (limits 0.1 and 0.9-1.1). |
| 2.10 | `bethe_constant_vs_pdg` | `kalman_material` | K derived from CLHEP against the PDG value 0.307075 MeV cm^2/mol, within 2e-6 relative. |
| 2.10 | `bethe_bloch_graphite` | `kalman_material` | Muon in graphite against the PDG table (0.2%) and, without density effect, against the formula evaluated independently (0.01%). |
| 2.10 | `density_effect_parametrisation` | `kalman_material` | Sternheimer delta: zero when not set, continuous at x1, logarithmic above, positive below x0 for a conductor. |
| 2.10 | `material_step_checks_hypothesis` | `kalman_material` | `material_step()` rejects a hypothesis with \|q\| <= 0, negative mass or NaN. |
| 2.10 | `fixed_budget_interval` | `material_types` | Interval of the layers and their order, along and against the motion (moved to the tests of the material component, `tests/standalone/material/`, with the same cases). |
| 2.10 | `separate_lookup_states` | `material_types` | Two probes of the same const budget have separate lookup states. The other tests of the material component are listed in its README. |
| 2.10 | `round_trip_with_layers_on_planes` | `kalman_material` | Forward and back with layers on both end planes, both directions: the initial state again, and a layer on the starting plane not crossed. |
| 2.10 | `energy_loss_direction` | `kalman_material` | Energy lost along the motion and gained against it, for both directions; charge sign kept. |
| 2.10 | `stopping_particle` | `kalman_material` | A slow muon stops in a thick layer: no result. |
| 2.10 | `empty_budget` | `kalman_material` | With no layer crossed, the result of the field-only `propagate()`, bit for bit. |
| 2.10 | `jacobian_vs_finite_differences` | `kalman_material` | F with field and material against finite differences, both directions, along and against the motion, for a muon and an alpha. |
| 2.5 | `distance_to_wire` | `kalman_filter` | Distance of closest approach d and position along the wire L. |
| 2.5 | `wire_geometry_checks` | `kalman_filter` | Checks of the `wire_geometry` constructor. |
| 2.5 | `wire_position_is_linear` | `kalman_filter` | The row H of `wire_position` independent of the state, and h(x + dx) = h(x) + H dx for large changes of the position and of the slopes. |
| 2.6 | `time_derivatives` | `kalman_filter` | dt_{TDC}/dt = 1, dt_{TDC}/d(q/p) = 0, and the derivative across the wire equal to side / (rho v_d) up to the small term from L. |
| 2.6 | `time_derivatives_vs_finite_differences` | `kalman_filter` | The whole row of the time model against Richardson-extrapolated central differences of the same model, on 2000 random states and wires (straight and stereo, both sides); relative tolerance 1e-6 plus the rounding bound of the differences, which only matters for derivatives close to zero. |
| 2.8 | `update_rejects_non_positive_weight` | `kalman_filter` | A weight that is zero, negative or NaN rejected; the default weight equal to 1; a small weight pulls less, a weight above 1 is accepted and pulls more; chi2 independent of the weight. |
| 2.8 | `symmetrize_takes_symmetric_part` | `kalman_filter` | `detail::symmetrize()` equal to (C + C^T) / 2 element by element, and an exactly symmetric matrix returned unchanged, bit for bit. |
| 2.9 | `pulls_on_toy_tracks` | `kalman_filter` | Pulls of the fitted parameters on toy tracks: filtered on the last plane (section 2.8) and smoothed on the first (section 5.3). |
| 2.11 | `weights` | `kalman_daf` | The weight formula at three temperatures; weight 1/2 at the cutoff; no 0 / 0 far above the cutoff; weights adding up to 1 without cutoff; a non-finite chi2 gets weight 0. |
| 2.11 | `known_sides_equal_plain_fit` | `kalman_daf` | With the true side only, T = {1} and no final pass, the DAF equals the plain filter and smoother, with both initial-weight options, in both directions; weights 1 and ndf = 30 - 6 without cutoff. |
| 2.11 | `left_right`, `backward_track` | `kalman_daf` | Left-right resolution, pulls on the first site and chi2/ndf on 250 toy tracks along +z and 200 along -z (section 5.4). |
| 2.11 | `noise` | `kalman_daf` | Noise digits on 20% of the planes: mean weight of the noise below 0.05; left-right resolution and pulls (section 5.4). |
| 2.11 | `final_pass_chi2` | `kalman_daf` | chi2/ndf with the final pass close to 1, above 1.1 without it, close to 1 with a diffuse seed; smoothed chi2 smaller. |
| 2.11 | `outlier` | `kalman_daf` | A TDC shifted by 20 sigma gets weight below 0.01 on both sides, and the 50 tracks are fitted. |
| 2.11 | `failures` | `kalman_daf` | Every `daf_status` with a reason, never an exception: invalid configurations, value-initialised settings, invalid inputs and hypotheses, propagation failure, covariance not positive definite, a skipped site, no measurements; empty result after a failure. |
| 2.11 | `candidate_order` | `kalman_daf` | The order of the candidates in a site does not change the result. |
| 2.11 | `prior_off_the_first_site` | `kalman_daf` | A seed upstream of the first site gives the same weights and states. |
| 2.11, 3 | `session_fit_matches_free_function` | `kalman_daf` | `session.fit` identical to `daf_fit()` with a probe of the same field and the same settings, bit for bit; copies of the DAF settings in the session; other settings give another result; a second fit overwrites the result; an unbound session throws. |
| 2.11, 3 | `session_fit_with_own_material` | `kalman_daf` | `session.fit(track, seed)` with a material of its own identical, bit for bit, to `daf_fit()` with a probe of the same budget; without material, identical to `daf_fit()` with an empty `fixed_material_budget`; the two differ; an explicit probe replaces the material of the session; an unbound session throws. |
| 2.11, 3 | `hypothesis_from_track` | `kalman_daf` | One session fits the same proton track with `track.hypothesis` = proton and = muon: each fit identical, bit for bit, to `daf_fit()` with that hypothesis; the fits differ, the proton is earlier on the first site and later on the last, and the elapsed time differs by the difference of the times of flight from the fitted momenta, within 0.1% (section 5.4). |
| 3 | `unbound`, `bound`, `move` | `kalman_session` | Unbound session (operations throw, no session from an unbound field or material probe), copies of the settings (DAF settings included), move leaving the source unbound; not copyable (`static_assert`). |
| 3 | `propagate_with_own_material` | `kalman_session` | `session.propagate(state, z, hyp)` of a session with a material identical to `propagate()` with a probe of the same budget, forward, backward and against the motion; the material used; an explicit probe replaces it. |
| 3 | `move_with_material` | `kalman_session` | The material probe moves with the session: the source unbound and without material, the target propagating through the material; assigning a session without material removes it. |
| 3 | `propagate_matches_free_function` | `kalman_session` | `session.propagate` identical to `propagate()` with a probe of the same field and the same settings, in both directions; another field gives another result. |
| 3 | `session_propagate_with_material` | `kalman_material` | `session.propagate` with a material identical to `propagate()` with a probe of the same field and the same settings, in both directions; the material and the step of the session used; an unbound session throws. |
| 3 | `wire_time_matches_free_function` | `kalman_session` | `session.wire_time` identical to `wire_time()` with the same calibration. |
| 3 | `missing_keys` | `kalman_engine` | An error naming each missing key, the `"daf"` and `"material_model"` sections and each of their keys included. |
| 3 | `material_model_errors` | `kalman_engine` | An unknown `type` (also in another case, or not a string), another key inside `"material_model"`, a `"material_model"` that is not an object, a missing `type`: each rejected with its message. |
| 3 | `material_model_none`, `material_model_stations` | `kalman_engine` | `"none"`: no material in the engine nor in its sessions. `"stations"`: the engine owns a budget of all the layers of the tracker (`description()`), its sessions have a material and propagate as `propagate()` with a probe of it, losing energy and adding scattering noise. |
| 2.10, 3 | `station_budget_layers` | `kalman_engine` | One layer of `station_material_budget` for each layer of `tracker_info`, sorted by z, with its centre, thickness and the properties of `sand::material_table` (every property, bit for bit); a 4 mm graphite target with X0 = 191.5 mm; no lookup state. |
| 2.10 | `station_budget_crossed_layers` | `kalman_engine` | The layers between two planes, forward and backward in order, with partly crossed layers at both ends (in if the centre is in the interval, out otherwise), ends on layer centres, nothing inside a gap, outside the tracker or for an empty interval, all of them across the tracker. |
| 2.10 | `station_budget_matches_fixed_budget` | `kalman_engine` | The binary search gives the layers of the linear scan of `fixed_material_budget` on the same layers, for 2000 random intervals in both directions. |
| 2.10 | `station_budget_errors` | `kalman_engine` | A material not in the table (named in the message), a layer without thickness and an X0 different from that of the table stop the construction. |
| 2.11, 3 | `fit_with_station_material` | `kalman_engine` | A 1 GeV/c muon simulated with a session of a `"stations"` engine through the first metre of the tracker, wire planes in three views at the gas layers, exact times, both sides: `session.fit(track, seed)` succeeds. |
| 3 | `configured_values` | `kalman_engine` | Configured values, the DAF settings included, and their copies in a session of the engine; the session propagates with the field of `sand::geoinfo` (three components, each of them used). |
| 3 | `invalid_configurations`, `field_key_rejected`, `daf_unknown_key` | `kalman_engine` | Rejection of invalid configurations, invalid DAF values included; a `"field"` key is unknown and the message points to the `"field_model"` key of `sand::geoinfo`; an unknown key in `"daf"` is rejected and named. |
| 3 | `geoinfo_without_field` | `kalman_engine_no_field` | Without a field in `sand::geoinfo` the engine is not built, and the message says how to configure it. |
| 3 | `042_kalman_engine` | `042_kalman_engine` | In a job: `make_session()` bound, settings of the engine in the session, the DAF settings included; propagation identical to `propagate()` with a probe of the same field; the helix of `helix_in_uniform_field` with the same numbers and tolerances; `max_step`, `max_slope` and `t0_offset` of the engine used; a simple fit with `session::fit()` (12 planes, both sides, exact times) succeeds, with the true side above 0.5 beyond 0.5 mm of drift and the q/p pull within 3; with `"none"` no material in the engine nor in the session, and `fit(track, seed)` identical, bit for bit, to `fit()` with an empty `fixed_material_budget`. |
| A | `helix_parametrisation` | `kalman_propagator` | State built from the helix parameters (both charge signs, positive, negative and zero dip, four values of phi_h, a unit charge and an alpha), propagated with the Runge-Kutta propagator to another point of the helix and compared with it: position within 10 nm, slopes within 1e-8, path length within 1e-4 relative; also \|v\|, the momentum and the inverse relations. |
| B | `covariance_forms_agree` | `kalman_filter` | The Joseph form computed by `update()`, the short form and the information form equal for the optimal gain, with and without a weight. |

`daf_toy_study` is not run by ctest: it is the manual study of the deterministic annealing filter on the
toy of `kalman_daf` (section 5.4), built with the tests and run by hand.

`gun_propagation_check.cpp` is not run by ctest. It compares the propagator with edep-sim trajectories of a particle
gun (section 5.2) and needs an edep-sim file; build it against `sand_tracker_kalman`, `sand_magnetic_field`,
`sand_particle_table` and ufw (include paths `src/data/tracker`, `src/data/common`, `include` and the Geant4 include
directory for CLHEP), ROOT and the edep-sim I/O library.

### 5.2 Propagator against the edep-sim truth

`gun_propagation_check` compares the propagator with the trajectories of a full simulation, in which the particle also
crosses material: the particle-gun samples simulated with the geometry `nd_hall_with_lar_tms_sand_drift1` (uniform
0.6 T along x inside the magnet). Each sample has 1000 events of one particle shot along +z from the centre of SAND,
with the kinetic energy given in the tables. For each pair of consecutive true trajectory points of the primary inside
the tracker (a cylinder of radius 1.5 m around the SAND axis, |x| < 1.5 m), the true state at the first point is
propagated to the z of the second and compared with the true state there (propagated minus true). The momentum of the
start state is the true momentum at the first point. The field is a `sand::uniform_field` of 0.6 T along x, read
through a `sand::field_probe`. The particle hypothesis comes from a `sand::particle_table` built by the program: m =
`particle_table::mass()`, |q| = |`particle_table::charge()`|, and q/p = sign(q) |q| / p.

Reference sample, μ⁻ of 1 GeV kinetic energy: 13231 pairs of points. The propagation distance between the two points of
a pair is 106.8 mm on average in z (rms 60.2 mm), 107.8 mm along the track (rms 60.8 mm). The statistical error on a
mean is rms / sqrt(13231), about 1.9 μm for dx and dy (an underestimate, since the pairs of the same track are
correlated).

| Propagator field | dx mean [μm] | dx rms [μm] | dy mean [μm] | dy rms [μm] | dty mean | dty rms | dt mean, rms [ps] |
|------------------|--------------|-------------|--------------|-------------|----------|---------|-------------------|
| 0.6 T (on)       | +1.4 ± 1.9   | 213         | -6.3 ± 1.9   | 222         | +0.00006 | 0.0027  | below 0.1, 0.1    |
| 0 (off)          | +1.4 ± 1.9   | 213         | +1280 ± 8    | 966         | +0.0184  | 0.0104  | -0.5, 0.5         |

"Field off" means the propagator run without field (B = 0) on the same truth, which was simulated with the field: it
shows the size of the bending over the steps (y is the bending coordinate), which the propagation with the field
removes. x is not bent, so dx is the same in the two rows. The rms of dx and dy with the field on is multiple
scattering and energy-loss fluctuations. The comparison uses the field-only `propagate()`; the same check with the
material of the stations is at the end of this section.

All 20 samples, field on (dx, dy in μm; the error on the mean is rms / sqrt(pairs)):

| Sample        | Pairs | dx mean | dx rms | dy mean | dy rms |
|---------------|-------|---------|--------|---------|--------|
| μ⁻ 500 MeV    | 12859 | -2.1    | 347    | -11.9   | 337    |
| μ⁻ 1 GeV      | 13231 | +1.4    | 213    | -6.3    | 222    |
| μ⁻ 1.5 GeV    | 13320 | +0.4    | 186    | -6.9    | 192    |
| μ⁻ 2 GeV      | 10635 | +1.4    | 198    | -2.9    | 188    |
| μ⁺ 500 MeV    | 12684 | -1.9    | 328    | +14.3   | 355    |
| μ⁺ 1 GeV      | 13250 | +2.7    | 216    | +9.7    | 274    |
| μ⁺ 1.5 GeV    | 12663 | -0.6    | 190    | +3.9    | 196    |
| μ⁺ 2 GeV      | 11581 | +0.2    | 175    | -1.2    | 178    |
| π⁻ 500 MeV    | 10285 | -7.7    | 742    | -21.8   | 1133   |
| π⁻ 1 GeV      | 8807  | +1.9    | 235    | -3.1    | 232    |
| π⁻ 1.5 GeV    | 6302  | -6.0    | 269    | -11.0   | 268    |
| π⁻ 2 GeV      | 5212  | -3.1    | 268    | -5.9    | 354    |
| π⁺ 500 MeV    | 10558 | +18.4   | 1383   | -5.5    | 1605   |
| π⁺ 1 GeV      | 8637  | -1.5    | 415    | -3.7    | 1071   |
| π⁺ 1.5 GeV    | 6305  | -1.5    | 303    | +1.1    | 414    |
| π⁺ 2 GeV      | 5245  | -2.9    | 253    | +2.2    | 258    |
| p 100 MeV     | 6459  | -25.3   | 867    | +43.1   | 1016   |
| p 200 MeV     | 12060 | +4.7    | 618    | +30.9   | 784    |
| p 500 MeV     | 9463  | -3.0    | 330    | +15.5   | 361    |
| p 750 MeV     | 8333  | +0.5    | 254    | +10.3   | 260    |

The pion samples have a larger rms, from a few pairs with large deviations (probably hadronic interactions of the
primary; not investigated).

**Open: the dy bias.** The mean dy is not zero within its statistical error for several samples: its sign follows the
charge and it decreases with the momentum roughly like the bending itself, about 0.5% of the bending over a step for
the muons (-6.3 μm against the +1280 μm of the field-off row at 1 GeV). This is the behaviour of a field slightly
lower on average than the uniform 0.6 T of the propagator along the selected points; energy loss, which the
field-only propagation ignores, would give the opposite sign. It is not yet understood and will be revisited with a
field map (section 4.3).

The time of flight agrees within 0.1 ps (rms) for all samples.

**With the material of the stations.** Validation of the `"stations"` material model (section 3.2) on the same
samples, with a uniform 0.6 T field and the station layers of the simulated geometry (645 layers):

- Propagator check: with `station_material_budget` the mean energy loss is applied between the two points, and the
  mean dy moves further from zero, by the sign of the bending: μ⁻ 1 GeV -8.2 ± 1.9 μm (field only -6.3), μ⁺ 1 GeV
  +11.6 ± 2.4 μm (+9.7); for the protons +63.6 ± 7.0 μm at 200 MeV (+30.5). The material therefore does not explain
  the bias; the energy loss adds to it, as expected if the bias comes from the field.
- DAF fits of the primary, one site per wire plane crossed (about 150 for the muons), times from the `wire_time` model
  smeared by 3.5 ns, both sides as candidates, seed smeared by (1 mm, 0.01, 10% of q/p, 2 ns). On the first site, with
  `"stations"`: momentum bias between -0.4% and +0.2% for the muons, pions and protons of 500 and 750 MeV (with
  `"none"`, -1.0% to -4.8%), resolution 3.1-3.4% for the muons; pull core widths 0.97-1.18 for x, y, tx, ty and t,
  1.18-1.29 for q/p (with `"none"`, 11-110 for ty and q/p); chi2/ndf 0.96-1.00 for the muons (1.5-2.1 with `"none"`).
  The q/p pulls are wider than 1: the fit uses the mean energy loss, without its fluctuations.
- Low-energy protons (100 and 200 MeV) mostly fail with `"stations"` (about 30% of the fits succeed): near the end of
  the range the mean energy loss of a thin layer, evaluated at the momentum on entry, stops the proton in a layer that
  the simulated proton crosses. Not addressed here.
- Cost, Debug build: 206 ms per fit of a 1 GeV muon with `"none"`, 332 ms with `"stations"` (x1.6), with 2.68 layers
  crossed on average per propagation step.

### 5.3 Toy fits

The toy fits check the whole filter and smoother, including the covariances, through the pulls of the fitted
parameters.

`pulls_on_toy_tracks` in `kalman_filter`: tracks generated with the same propagator (no material) in a uniform 0.6 T
field, 120 planes every 10 mm in three views (0, +5 and -5 degrees), wire pitch 10 mm, TDC time from the `wire_time`
model smeared with a Gaussian of width `time_resolution` = 3.5 ns, momentum 600 MeV plus a half-Gaussian of 400 MeV,
alternating charge, the true side for every hit (so there is no left-right ambiguity). The pull of a parameter is
(fitted - true) / sqrt(C_{ii}). With `n_toys` toy tracks the statistical error is `1/sqrt(n_toys)` on the mean of a pull
and about `1/sqrt(2 n_toys)` on its width.

In ctest, with `n_toys` = 300 (errors 0.058 on the mean and 0.041 on the width), all the means and widths are within
2.3 standard deviations of their expected values; the largest deviation is the width of the smoothed x, 1.094.

The same study with `n_toys` = 3000 (run outside ctest, which keeps 300 for its run time; errors 0.018 on the mean,
0.013 on the width):

| Parameter | Filtered, last plane: mean | width | Smoothed, first plane: mean | width |
|-----------|----------------------------|-------|-----------------------------|-------|
| x         | -0.037                     | 1.018 | +0.035                      | 0.995 |
| y         | -0.038                     | 1.005 | -0.017                      | 1.001 |
| tx        | -0.041                     | 1.004 | -0.041                      | 1.004 |
| ty        | -0.040                     | 0.995 | +0.034                      | 1.005 |
| q/p       | -0.038                     | 0.995 | -0.038                      | 0.995 |
| t         | +0.000                     | 1.001 | +0.001                      | 1.001 |

In both runs the q/p pulls are the same on the two planes: without material q/p is constant along the track, and the
smoothed value on the first plane is the filtered value on the last.

All widths are within 1.5 standard deviations of 1, so the 1.094 of the ctest run is a fluctuation. The means are
within 2.3 standard deviations of 0; the pulls of the parameters of one track are strongly correlated, so the twelve
entries are not independent tests.

### 5.4 Deterministic annealing filter on toy tracks

**Toy.** The toy of `kalman_daf`. Detector: 30 wire planes 50 mm apart, 10 mm pitch, a 4 mm graphite layer every
three planes, 0.6 T along x. Calibration: `time_resolution` = 3.5 ns, `drift_velocity` = 0.05 mm/ns,
`wire_velocity` = 200 mm/ns, no offset; `max_step` = 50 mm. The wires are oriented as in `sand::geoinfo::drift_info`:
in the 0 degree view (X) they run along x and measure y, the bending coordinate; the U and V views are rotated by -5
and +5 degrees; the readout end is at smaller x. Tracks: 1 GeV/c muons generated with the library, with random
scattering at each layer. On each plane the closest wire, with its TDC time smeared by the resolution; the drift
distance is at most half the pitch, 5 mm. Seed: the true state on the first site smeared with, and carrying, a
diagonal covariance; unless stated, sigma(x, y) = 1 mm, sigma(tx, ty) = 0.01, sigma(q/p) = 10%, sigma(t) = 2 ns. DAF
settings `standard_daf()` (section 2.11, final pass included), both sides of each wire as candidates.

All the numbers come from the current code. The samples of 200-250 tracks are those of `kalman_daf`, which prints
them with `--log_level=message`. The larger samples (1000 tracks, the seed table and the variants) come from the
manual study `daf_toy_study` (`tests/standalone/kalman/daf_toy_study.cpp`), with the same toy
(`kalman_daf_toy.hpp`) and its own random seeds; it is built with the tests and run by hand:

```
build/tests/standalone/kalman/daf_toy_study --log_level=message
```

It takes about 9 minutes in a Debug build. With 500 tracks the statistical error of an efficiency of 97-99% in one
drift bin is 0.2-0.4%.

**ctest samples.** 250 forward, 200 backward and 250 noise tracks. Fraction of sites where the true side gets weight
above 0.5, by drift distance:

| Drift [mm] | 0-0.1 | 0.1-0.25 | 0.25-0.5 | 0.5-1 | 1-2   | 2-3   | 3-5   |
|------------|-------|----------|----------|-------|-------|-------|-------|
| forward    | 52%   | 80%      | 94%      | 98.9% | 99.8% | 99.7% | 99.5% |
| backward   | 56%   | 81%      | 98%      | 99.5% | 99.8% | 99.7% | 99.3% |
| 20% noise  | 45%   | 73%      | 94%      | 97.0% | 97.1% | 98.0% | 98.5% |

Pulls of the smoothed parameters on the first site. The core width is the RMS of the pulls within ±4; the statistical
error of the means is about 0.065.

|                      | x     | y     | tx    | ty    | q/p   | t    |
|----------------------|-------|-------|-------|-------|-------|------|
| forward: mean        | -0.01 | 0.08  | 0.04  | -0.11 | 0.06  | 0.22 |
| forward: core width  | 0.92  | 1.00  | 0.98  | 1.02  | 0.96  | 0.98 |
| forward: RMS         | 0.92  | 1.12  | 0.98  | 1.02  | 0.96  | 0.98 |
| backward: mean       | 0.04  | -0.01 | 0.03  | -0.01 | -0.13 | 0.18 |
| backward: core width | 0.92  | 1.02  | 0.99  | 1.03  | 1.03  | 1.02 |
| backward: RMS        | 0.92  | 1.02  | 0.99  | 1.03  | 1.03  | 1.19 |
| noise: mean          | -0.02 | -0.03 | -0.06 | -0.01 | -0.03 | 0.31 |
| noise: core width    | 0.98  | 1.15  | 0.95  | 1.09  | 1.05  | 1.10 |
| noise: RMS           | 0.98  | 1.44  | 1.09  | 1.18  | 1.05  | 1.10 |

- Time on the first site, fitted minus true: +0.16 ns (forward), +0.14 ns (backward), +0.22 ns (noise), for an RMS of
  0.76-0.99 ns.
- chi2/ndf: mean 0.91 (forward), 0.93 (backward), 0.98 (noise); with the smoothed residuals 0.79-0.84. Sites close to
  the wire, where the two sides share the weight, count as one measurement in ndf and contribute little to chi2.
- Noise (another wire one or two cells away, random TDC time in the drift window, on 20% of the planes): mean weight
  of the noise candidates 0.0009.
- Passes: 9.7-10.4 on average, final pass included. 97% (forward), 94.5% (backward) and 94% (noise) of the fits
  converge within the 10 extra passes.
- A TDC time shifted by 20 sigma gets weight below 1e-61 on both sides in 50 tracks out of 50, and the tracks are
  fitted.
- With the true sides given and weights 1 (`final_pass_chi2`, 60 tracks): chi2/ndf 0.96 with the final pass, 1.23
  without it, 0.96 with a seed that is diffuse to begin with; 0.81 with the smoothed residuals.

**1000 forward tracks.** Efficiency 98.8%, 99.4%, 99.5% and 99.5% in the bins 0.5-1, 1-2, 2-3 and 3-5 mm. Pull means
within ±0.04, except the time (+0.19); core widths 0.99-1.05; beyond 5: 0.7% of the y pulls, 0.4% of the ty pulls,
none for the others. Time on the first site +0.15 ns (RMS 0.76 ns). chi2/ndf 0.92, 0.80 with the smoothed residuals.
10.2 passes on average, 95.7% converged. With the true sides given and weights 1 (1000 tracks): chi2/ndf 1.00 with the
final pass, 1.25 without it, 1.00 with a diffuse seed; 0.83 with the smoothed residuals.

**Station material.** The same 1000 forward tracks (same random seed) simulated and fitted with the material of the
tracker stations instead of the toy graphite layers: a `station_material_budget` of the drift geometry, shifted along
z so that the 30 planes see the first 1.5 m of the tracker (318 layers instead of 9). No failure; pull means within
±0.03 except the time (+0.15); core widths 0.97-1.04, beyond 5: 0.3% of the y pulls; chi2/ndf 0.94, 0.76 with the
smoothed residuals; 10.4 passes, 93.5% converged; true side above 0.5 in 97.2% of the sites (97.5% with the toy
layers).

**Seed.** 500 forward tracks per line, `standard_daf()`. Fraction of sites where the true side gets weight above 0.5,
by drift distance, with the mean of the time pull on the first site and the RMS of the q/p pull. sigma(q/p) is 25% of
q/p in the lines with 0.05 on the slopes, 10% in the others.

| sigma(x, y) | sigma(tx, ty) | sigma(t) | 0.5-1 mm | 1-2 mm | 2-3 mm | 3-5 mm | t pull mean | q/p pull RMS |
|-------------|---------------|----------|----------|--------|--------|--------|-------------|--------------|
| 10 mm       | 0.05          | 20 ns    | 76.1%    | 77.4%  | 83.7%  | 85.0%  | 5.70        | 1.37         |
| 5 mm        | 0.05          | 10 ns    | 95.4%    | 96.5%  | 97.6%  | 97.4%  | 0.82        | 1.08         |
| 1 mm        | 0.01          | 10 ns    | 97.2%    | 98.0%  | 98.3%  | 98.8%  | 0.36        | 1.02         |
| 2 mm        | 0.02          | 5 ns     | 98.7%    | 99.3%  | 99.5%  | 99.1%  | 0.23        | 0.94         |
| 5 mm        | 0.05          | 2 ns     | 99.3%    | 99.7%  | 99.6%  | 99.6%  | 0.21        | 1.04         |
| 2 mm        | 0.02          | 2 ns     | 99.1%    | 99.4%  | 99.5%  | 99.6%  | 0.21        | 1.04         |
| 1 mm        | 0.01          | 2 ns     | 99.5%    | 99.6%  | 99.6%  | 99.6%  | 0.13        | 1.00         |
| 0.5 mm      | 0.005         | 1 ns     | 99.5%    | 99.7%  | 99.9%  | 99.8%  | 0.15        | 1.02         |

**Variants.** 500 forward tracks per line; for each seed the variants use the same tracks. Same efficiency as above.

| Seed           | Settings                              | 0.5-1 mm | 1-2 mm | 2-3 mm | 3-5 mm | Failed fits |
|----------------|---------------------------------------|----------|--------|--------|--------|-------------|
| 5 mm, 10 ns    | `standard_daf()`                      | 96.3%    | 97.6%  | 98.1%  | 98.3%  | 0           |
| 5 mm, 10 ns    | no variance annealing                 | 71.9%    | 73.5%  | 80.1%  | 82.4%  | 3           |
| 5 mm, 10 ns    | `prediction` initial weights          | 96.7%    | 97.3%  | 97.9%  | 98.1%  | 1           |
| 5 mm, 10 ns    | one pass at 81: {81, 9, 4, 1, 1}      | 66.7%    | 72.8%  | 79.5%  | 81.0%  | 0           |
| 1 mm, 2 ns     | `standard_daf()`                      | 99.5%    | 99.5%  | 99.4%  | 99.6%  | 0           |
| 1 mm, 2 ns     | no variance annealing                 | 99.5%    | 99.1%  | 99.3%  | 99.7%  | 0           |
| 1 mm, 2 ns     | `prediction` initial weights          | 97.5%    | 96.9%  | 97.3%  | 97.0%  | 0           |
| 1 mm, 2 ns     | one pass at 81: {81, 9, 4, 1, 1}      | 97.6%    | 98.3%  | 99.0%  | 98.4%  | 0           |
| 1 mm, 2 ns     | true side only (one candidate a site) | 99.7%    | 99.9%  | 99.8%  | 99.8%  | 0           |

The failed fits end with a smoothed covariance that is not positive definite, after 12-17 passes. With the true side
given, 99.83% of all the sites have weight above 0.5.

**Particle hypothesis** (`hypothesis_from_track`). One 1 GeV/c proton track, fitted by the same session with the
proton and the muon hypothesis: the time on the first site is 0.90 ns earlier with the proton, the time on the last
site 0.87 ns later. The elapsed time from the first to the last site differs by 1.7717 ns between the two fits,
against 1.7718 ns from the fitted momenta and 1/beta of the two masses, and 1.79 ns at the true momentum of the
start. Over 40 such tracks, chi2/ndf is 1.06 with the proton hypothesis and 1.25 with the muon one (printed by the
test, not checked).

## Appendix A. Relation to the helix parametrisation

Other SAND track fits describe a track in a uniform field along x by the helix parameters (x, y, 1/R~,
tan lambda_dip, phi_h) (phi_h is called phi in those fits; the subscript keeps it apart from the right-hand side phi of
section 2.2). Below are their relations to the state of section 2.1.

**Helix.** Take the field B = (Bx, 0, 0) with Bx > 0, as in SAND. The bending plane is (z, y). From the equation of
motion of section 2.2, dtau/ds = kappa (q/p) (tau x B) with tau x B = (0, tau_z Bx, -tau_y Bx): the transverse
direction (tau_z, tau_y) rotates in the (z, y) plane, from z towards y when q > 0 (counterclockwise) and the other way
when q < 0, with radius R = p_{perp} / (kappa |q| Bx), p_{perp} = p cos lambda_dip the momentum component
perpendicular to the field. The component along the field is constant: p_x = p sin lambda_dip, which defines the dip
angle lambda_dip from the bending plane. With phi_h the azimuth of the track point around the axis of the helix
(zc, yc), and phi_{h0} its value at x = x0, the helix is

```
z = zc + R cos phi_h
y = yc + R sin phi_h
x = x0 + sign(q) R tan(lambda_dip) (phi_h - phi_{h0})
```

The particle moves towards increasing phi_h for q > 0 and decreasing phi_h for q < 0: its transverse arc length grows
as R dphi_h sign(q), and x grows by tan(lambda_dip) per unit of transverse arc length. The direction of motion is

```
(p_x, p_y, p_z) = p ( sin lambda_dip,  sign(q) cos lambda_dip cos phi_h,  -sign(q) cos lambda_dip sin phi_h )
```

and the signed curvature is 1/R~ = sign(q) / R. (For Bx < 0, replace sign(q) by sign(q Bx) everywhere and Bx by |Bx|
in R.)

**Slopes.** Differentiating the helix with respect to phi_h, dz/dphi_h = -R sin phi_h, dy/dphi_h = R cos phi_h and
dx/dphi_h = sign(q) R tan(lambda_dip), so

```
ty = (dy/dphi_h) / (dz/dphi_h) = -cot phi_h
tx = (dx/dphi_h) / (dz/dphi_h) = -sign(q) tan(lambda_dip) / sin phi_h
```

and the direction of the state is sigma = sign(p_z) = -sign(q) sign(sin phi_h). The state cannot represent the points
with sin phi_h = 0, where the track is parallel to the planes (section 2.1).

**Charge over momentum.** From p cos lambda_dip = kappa |q| Bx R, with q in units of e:

```
q/p = sign(q) |q| cos(lambda_dip) / (kappa |q| Bx R) = cos(lambda_dip) (1/R~) / (kappa Bx)
```

|q| cancels: the helix fixes q/p, not p, as the curvature of section 2.2 depends on q/p only. The momentum then needs
the particle hypothesis, p = |q| / |q/p| (section 2.1).

**Inverse relations.** From a state (with sign(q) = sign(q/p)):

```
tan(lambda_dip) = sigma tx / sqrt(1 + ty^2)
phi_h           = atan2(-sign(q) sigma, sign(q) sigma ty)
1/R~            = (q/p) kappa Bx / cos(lambda_dip)
```

**Path length in a layer.** Since ds/dz = sigma |v| (section 2.2), a layer of thickness Delta z (small enough for v to
be constant across it) is crossed over the path length (Delta l in the helix fits)

```
Delta s = |Delta z| |v|,    |v| = sqrt(1 + tx^2 + ty^2) = 1 / (cos(lambda_dip) |sin phi_h|)
```

the last form from 1 + tan^2(lambda_dip) / sin^2(phi_h) + cot^2(phi_h) = (1 + tan^2(lambda_dip)) / sin^2(phi_h).
Between two points of the helix the path length is R |phi_{h1} - phi_{h0}| / cos(lambda_dip).

**Covariance update.** The helix fits update the covariance in the information form, equivalent to the Joseph form of
this library for the optimal gain (appendix B).

The relations above are checked by `helix_parametrisation` (section 5.1).

## Appendix B. Equivalent forms of the covariance update

With S = H C_{k|k-1} H^T + V and the optimal gain K = C_{k|k-1} H^T S^-1 (S is a scalar here, so S^-1 = 1/S), the
Joseph form (section 2.8) reduces to two other forms in common use. Expanding it:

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

## 6. References

1. Wikipedia, "Kalman filter", https://en.wikipedia.org/wiki/Kalman_filter, including the Rauch-Tung-Striebel
   smoother (cited in sections 1, 2.8 and 2.9).
2. R. Fruhwirth, "Application of Kalman filtering to track and vertex fitting", Nucl. Instrum. Meth. A 262 (1987)
   444 (cited in sections 1 and 2.8).
3. Wikipedia, "Runge-Kutta methods", https://en.wikipedia.org/wiki/Runge%E2%80%93Kutta_methods (cited in section
   2.2).
4. Particle Data Group, S. Navas et al., "Review of Particle Physics", Phys. Rev. D 110 (2024) 030001, chapter
   "Passage of particles through matter", https://pdg.lbl.gov (cited in sections 2.4 and 2.10, for the Highland formula
   and the Bethe-Bloch formula).
5. R. Fruhwirth and A. Strandlie, "Track fitting with ambiguities and noise: a study of elastic tracking and
   nonlinear filters", Comput. Phys. Commun. 120 (1999) 197 (cited in section 2.11).
6. R. M. Sternheimer, M. J. Berger and S. M. Seltzer, "Density effect for the ionization loss of charged particles in
   various substances", Atomic Data and Nuclear Data Tables 30 (1984) 261 (cited in section 2.10).
7. Particle Data Group, "Atomic and nuclear properties of materials", https://pdg.lbl.gov/AtomicNuclearProperties
   (cited in section 2.10, for the properties and the Sternheimer parameters of the layers).
