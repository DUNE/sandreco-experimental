# Kalman filter: propagation and material

How the library carries a state from one plane to another: the propagator f in the magnetic field, its Jacobian F,
the process noise Q of the multiple scattering, the material step with the mean energy loss, and the material models
of the engine. The symbols are those of [Notation](conventions.md#notation).

## Propagator f

**Definition.** The propagator f_k gives the state on plane k from the state on plane k - 1 by integrating the
equations of motion of a charged particle in the magnetic field. `propagate(state, z_target, hyp, probe, config)`
moves a state to another plane with a fourth-order Runge-Kutta in z and transports its covariance ([Propagation matrix F](#propagation-matrix-f)).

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
dqop/dz = 0                                         (no energy loss in the field: see Material effects)
dt/dz   = (ds/dz) / (beta c) = sigma * |v| * sqrt(1 + (m/|q|)^2 (q/p)^2) / c
```

where m and |q| are the mass and the absolute charge of the particle hypothesis ([State x and covariance C](conventions.md#state-x-and-covariance-c)), and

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
the material step takes the path in each layer from its thickness and the slopes ([Material effects](#material-effects)).

**Implementation.** `propagator.hpp`, `propagator.cpp`: `propagate()` does the Runge-Kutta loop and returns a
`propagation_result` (`out`, `F`, `path_length`), or nothing if the track becomes too steep (|tx| or |ty| above
`max_slope`); `detail::derivatives()` computes phi (output `f`) and A, with m/|q| in the local `mq`. `propagate()`
throws `std::invalid_argument` if `max_step` or `max_slope` is not positive ([Configuration](usage.md#configuration)). The comparison with the
edep-sim truth is in [Propagator against the edep-sim truth](validation.md#propagator-against-the-edep-sim-truth).

**Approximations.** The field propagation has no material. The overload with a `sand::material_probe` applies the mean
energy loss to q/p at the centre of each layer crossed, between field propagations ([Material effects](#material-effects)).

## Propagation matrix F

**Definition.** F_k = df_k/dx is the 6 x 6 Jacobian of the state on plane k with respect to the state on plane
k - 1, the transport Jacobian. It carries the covariance from one plane to the next and links the planes in the
smoother.

**Formula and derivation.** The Jacobian `F = d x(z1) / d x(z0)` satisfies

```
dF/dz = A(x(z), z) F,    F(z0) = I,    A = dphi/dx
```

and is integrated with the same Runge-Kutta stages ([Propagator f](#propagator-f)), using the A_i of each stage (computed with the field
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

and the components of phi ([Propagator f](#propagator-f))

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
each layer ([Material effects](#material-effects)). In the code, `ax`, `ay` are a_x, a_y, `nv`
is |v|, `kq` is sigma kappa (q/p) and `g` is the square root; the terms in parentheses are `dax_dtx`, `dax_dty`,
`day_dtx`, `day_dty`.

F transports the covariance as in step 1 of [The Kalman filter in brief](kalman_in_brief.md).

**Implementation.** `propagate()` integrates F together with the state and returns it in `propagation_result::F`;
the transported covariance is `propagation_result::out.cov`. `A` is computed analytically by `detail::derivatives()`.
The caller keeps F in `filter_step::F` for the smoother. The pulls of the [toy fits](validation.md#toy-fits) check the transported
covariance as a whole.

**Approximations.** The field is read at every stage, but its derivatives with respect to the position (the field
gradients) are neglected in A, which is exact for a uniform field.

## Process noise matrix Q

**Definition.** Q_k is the 6 x 6 covariance added to the predicted state on plane k for the material crossed from
plane k - 1. It is the multiple scattering in the layers of the material ([Material effects](#material-effects)). Scattering spreads
the slopes, and through them the positions on the following planes. Without material, or with the field-only
`propagate()`, Q_k = 0.

**Formula.** In a layer of radiation length X0, crossed over the path Delta s = Delta z |v| ([Relation to the helix parametrisation](conventions.md#relation-to-the-helix-parametrisation)), the rms of the
projected scattering angle is the Highland formula (reference [4]):

```
theta0 = 13.6 MeV / (beta p) * |q| * sqrt(Delta s / X0) * [ 1 + 0.038 ln( Delta s q^2 / (X0 beta^2) ) ]
```

with p = |q| / |q/p| and beta = p / E for the particle hypothesis ([State x and covariance C](conventions.md#state-x-and-covariance-c)). The two projected angles are
independent, each with rms theta0. On the slopes they give the noise of a thin scatterer:

```
Q(tx, tx) = theta0^2 (1 + tx^2) |v|^2
Q(ty, ty) = theta0^2 (1 + ty^2) |v|^2
Q(tx, ty) = theta0^2 tx ty |v|^2
```

All the other elements are zero. The noise of a layer is added after the layer and transported to the target plane by
the field propagation that follows ([Material effects](#material-effects)).

**Implementation.** `material.hpp`, `material.cpp`: `highland_theta0(p, hyp, length, x0)` gives theta0 and
`scattering_noise(theta0, tx, ty)` the matrix. `material_step()` evaluates them at the centre of the layer with the
midpoint momentum ([Material effects](#material-effects)). The empirical constants are `s_highland_e0` (13.6 MeV) and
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

## Material effects

**Definition.** The material is a sequence of thin layers perpendicular to z. The overload
`propagate(state, z_target, hyp, probe, material, config)` crosses the layers between the two planes. At the centre of
each layer the mean energy loss changes q/p, and multiple scattering adds the noise Q of [Process noise matrix Q](#process-noise-matrix-q).
`session::propagate(state, z_target, hyp, material)` calls it with the probe and the settings of the session.

**Layers.** The types of the material are in the material component, `src/data/common/material`
([README](../../src/data/common/material/README.md)), library `sand_material`, which the core links; the core has no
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

The density and <Z/A> keep the units of the PDG tables (reference [7]). This is an exception to [Units, frame and field](conventions.md#units-frame-and-field): their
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

**Algorithm.** For each layer, in order: field propagation to the centre of the layer ([Propagator f](#propagator-f)), then
`material_step()`. After the last layer, field propagation to z_target. With F_f the Jacobian of a field step and F_m
the one of a material step:

```
C <- F_m (F_f C F_f^T) F_m^T + Q                 at each layer
F  = F_f,last F_m,n F_f,n ... F_m,1 F_f,1
```

F has no noise. It is the derivative of the propagated state, which the smoother needs ([Smoother](measurement_update.md#smoother)). The noise is in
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
sign(q) |q| / p1. theta0 ([Process noise matrix Q](#process-noise-matrix-q)) uses the momentum at Em. The time is not changed by the step. A straight track
(q/p = 0) is unchanged and gets no noise.

Accuracy: on the layers crossed by the simulated protons of 100 and 200 MeV
([With the material of the stations](validation.md#with-the-material-of-the-stations)), the energy loss of one step is compared with a reference
that integrates the same dE/dx along the path with 10^4 Runge-Kutta steps. The relative error of the loss, by the
fraction of the kinetic energy lost in the layer:

| Loss / kinetic energy | Median | Maximum |
| --- | --- | --- |
| below 1% | 1e-9 | 6e-7 |
| 1% to 3% | 5e-6 | 1.3e-5 |
| 3% to 10% | 4e-5 | 1.4e-4 |
| 10% to 30% | 2e-4 | 1.7e-3 |
| above 30% | 4e-3 | 0.14 |

The largest errors are in the last layers before the proton stops. Losing and then gaining the energy in the same layer
gives back the kinetic energy within 5e-5.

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

## Material models

The `"material_model"` key of the engine ([Configuration](usage.md#configuration)) chooses the material that
the sessions propagate through: `"stations"`, the layers of the tracker stations described below, or `"none"`, no
material, so that the sessions propagate in the field only.

**Material of the tracker stations.** `station_material_budget` (`station_material.hpp`, engine layer) is the material
of the engine with `"material_model" : { "type" : "stations" }` ([Configuration](usage.md#configuration)). It is built once from the layers of
every station of `geoinfo::tracker_info` (`docs/geoinfo_tracker_materials.md`) and the properties of
`sand::material_table`: each layer becomes a `sand::material_layer` with

```
z         = (z_min + z_max) / 2
thickness = z_max - z_min
material  = sand::material_table::at(material name of the layer)
```

taken as they are (the table and the layers agree on units). The layers of all stations are kept in one list sorted
by z; `crossed_layers()` finds those of an interval by binary search on the centres and applies the interval rule
of [Material effects](#material-effects). A layer is a thin scatterer at its centre, so a layer whose slab contains an end of the interval is crossed
whole if its centre is in the interval, and not at all otherwise. Only z, the direction and z_target are used: the
layers cover the whole plane, also outside the transverse extent of the station. The construction stops the job for
a material that is not in the table (the message names it), a layer without thickness, or a radiation length that
differs from that of the table for the same material (both come from the same `TGeoMaterial`, so a difference means
two different geometries). The budget has no lookup state and is immutable: one object serves every probe and thread.

- The gaps between stations are not described: `tracker_info` samples the material inside the station boxes only, so
  there is no layer between two stations (nor before the first or after the last). Describing them is outside this
  budget.
- The layers are those of `tracker_info`, not merged or simplified: 645 in the drift chambers of the test geometry,
  about 230 per STT radiator station. See [Propagator against the edep-sim truth](validation.md#propagator-against-the-edep-sim-truth) for the cost.

Planned: a `"geometry"` type, an implementation of `sand::material_budget` that walks the ROOT geometry, with its
navigator in the lookup state of the probe, which would also describe the gaps between the stations.

## Known limits and planned extensions

- Tracks that stop in the tracker: fitted along the motion, the protons of 100 and 200 MeV mostly fail with
  `"stations"`. The energy loss amplifies the q/p error of the seed, and when the momentum of the fit is slightly low
  the energy-loss step stops the particle before the last site, correctly for that energy; the energy-loss step itself
  is accurate ([Material effects](#material-effects)). Fitted against the motion, where the energy only grows, 99.6-99.7%
  succeed ([Fit direction](daf.md#fit-direction), results in [Fit direction](validation.md#fit-direction)). The
  direction is chosen by the caller; the q/p errors of these fits stay too small until issue
  [170](https://baltig.infn.it/dune/sandreco/-/issues/170). Issue [169](https://baltig.infn.it/dune/sandreco/-/issues/169).
- Energy-loss fluctuations: the material step applies the mean energy loss only, without straggling, and q/p gets no
  noise ([Process noise matrix Q](#process-noise-matrix-q), [Material effects](#material-effects)); the q/p pulls of the
  fits of the particle-gun samples are wider than 1. Issue [170](https://baltig.infn.it/dune/sandreco/-/issues/170).
- Field map: the field comes from `sand::geoinfo` ([Units, frame and field](conventions.md#units-frame-and-field)). A
  non-uniform map will be another type of `sand::magnetic_field`, read through the same `sand::field_probe`. The
  bias of dy in the comparison with the edep-sim truth ([Open: the dy bias](validation.md#open-the-dy-bias)) will be
  revisited with it.
- Material between the stations: not described by `"stations"` ([Material models](#material-models)).

References [3], [4], [6] and [7] are listed in [References](README.md#references).
