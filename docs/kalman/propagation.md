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
plane k - 1. It is the multiple scattering and the fluctuations of the energy loss in the layers of the material
([Material effects](#material-effects)). Scattering spreads the slopes, and through them the positions on the following
planes; the energy-loss fluctuations spread q/p. Without material, or with the field-only `propagate()`, Q_k = 0.

**Formula.** In a layer of radiation length X0, crossed over the path Delta s = Delta z |v| ([Relation to the helix parametrisation](conventions.md#relation-to-the-helix-parametrisation)), the rms of the
projected scattering angle is the Highland formula (reference [4]) with its logarithm on the radiation lengths T
traversed by the whole track:

```
theta0 = 13.6 MeV / (beta p) * |q| * sqrt(Delta s / X0) * [ 1 + 0.038 ln( T' q^2 / beta^2 ) ],   T' = max(T, Delta s / X0)
```

with p = |q| / |q/p| and beta = p / E for the particle hypothesis ([State x and covariance C](conventions.md#state-x-and-covariance-c)), both at the centre of the
layer, and T in radiation lengths (x / X0). Reference [4] gives the formula for a thickness x crossed at once, with
x / X0 in the logarithm (a single slab: T = its own Delta s / X0); the logarithm describes the core of the distribution
of the whole material crossed and is not additive. A track crosses hundreds of thin layers (645 in the drift chambers):
with the logarithm of each layer the angles add up to 21% less than the formula on the radiation lengths of the track
([Material scan and Highland per layer](validation.md#material-scan-and-highland-per-layer)). So each layer keeps a
variance proportional to its own Delta s / X0, and the logarithm is that of the track: for constant momentum the
squares of the angles of layers whose Delta s / X0 sum to T add up exactly to the square of the angle of the whole
T. T' is at least the Delta s / X0 of the layer, which the track crosses in any case; with T = 0 the formula is the one
of the layer alone.

The two projected angles are independent, each with rms theta0. On the slopes they give the noise of a thin scatterer:

```
Q(tx, tx) = theta0^2 (1 + tx^2) |v|^2
Q(ty, ty) = theta0^2 (1 + ty^2) |v|^2
Q(tx, ty) = theta0^2 tx ty |v|^2
```

The fluctuations of the energy loss in the layer give the noise of q/p
([Energy-loss fluctuations](#energy-loss-fluctuations)):

```
Q(q/p, q/p) = (d(q/p)/dE)^2 var(E),    d(q/p)/dE = -q E / p^3
```

All the other elements are zero. The noise of a layer is added after the layer and transported to the target plane by
the field propagation that follows ([Material effects](#material-effects)).

**Traversed radiation lengths.** T is approximated by the material crossed along a straight line, given by the
material model: `sand::material_budget::radiation_lengths(st, position, tx, ty, direction, z_target)` (through a
`sand::material_probe`), the sum of Delta s / X0 of the layers crossed from the plane of `position` to `z_target`, with
Delta s = thickness x sqrt(1 + tx^2 + ty^2) at the slopes of the line. As in `crossed_layers()`, the line starts at
`position`, on its plane z = `position.z()`. The base class implements it on top of `crossed_layers()`, so every model
has it; a model that walks the geometry can override it. The layers on the two planes follow the interval rule of
[Material effects](#material-effects), which depends on the direction of motion only: the same line between the same
planes gives the same T whichever plane is the start. A straight line is enough: T enters only through 0.038 ln T, and
an error of 10% on T is about 0.4% on theta0. Where T comes from:

- in a fit, `daf_fit()` (and so `session::fit()`) computes it once, before the first pass, along the straight line of
  the seed (its slopes and direction of motion) from the point of the line on the first site to the last site. This is
  the only place where T is set: no fit function takes it from the caller. The fit uses the same T in every pass and
  propagation and returns it in `daf_result::traversed_radiation_lengths`. A fit along the motion and one against it
  count the same layers; their seeds are at the two ends of the track, so in a field their slopes differ and T differs
  by the change of the path-length factor (a few percent in the toy of `kalman_daf`, 0.3% on theta0);
- in a propagation outside a fit, `session::propagate()`, T is the radiation lengths of that propagation: the material
  from the plane of the input state to the target plane, along the straight line of the input state. This is the
  material that the propagation crosses, which is what the formula asks for;
- the free `propagate(state, z_target, hyp, probe, material, traversed_radiation_lengths, config)` and the material
  steps take T as a plain argument, `traversed_radiation_lengths`; nothing in the library holds it.

There is no configuration key for T. With `"none"` there is no material and no scattering.

**Implementation.** `material.hpp`, `material.cpp`: `highland_theta0(p, hyp, length, x0, traversed_radiation_lengths)`
gives theta0, the only form of the formula (a single slab is T = its own Delta s / X0), and `scattering_noise(theta0,
tx, ty)` the matrix. `material_step()` evaluates them at the centre of the layer with the midpoint momentum
([Material effects](#material-effects)); since the midpoint and T are the same in the two directions, a forward and a
backward step through a layer add the same noise. A negative or not finite T is rejected with `std::invalid_argument`
(`check_traversed_radiation_lengths()`). The empirical constants are `s_highland_e0` (13.6 MeV) and
`s_highland_log_coefficient` (0.038). theta0 is set to zero where the bracket is negative (T' below about 4e-12).

**Approximations.**

- thin layer: the scattering is a change of the slopes at the centre of the layer. The displacement inside the layer
  is neglected;
- theta0 is computed with the momentum in the middle of the layer, after half of the energy loss. The logarithm is
  the one of the whole track, but beta is that of the layer, so for a particle that slows down the sum of the
  variances is not exactly the Highland variance of the track at any single momentum; the variance of each layer
  scales as 1 / (beta p)^2 as in the usual sum of Highland terms;
- one Gaussian per layer, with the logarithm of the track: the q/p error of the fit, which collects the scattering of
  the whole track, gets the width that the formula gives for the whole material (q/p pulls 1.01-1.05 for the muons,
  1.01 and 1.11 for the protons of 500 and 750 MeV, from 1.16-1.25 with the logarithm per layer,
  [Highland on the traversed radiation lengths](validation.md#highland-on-the-traversed-radiation-lengths)); the
  slopes on the first site depend on the few stations near it, whose angle is smaller than the share of the track that
  the formula gives them, so their errors are slightly too large (slope pulls 0.87-1.00 for the muons, up to 15%
  over-covered). This is the safe side for the vertex: the extrapolation of a track to its vertex is slightly
  over-covered rather than under-covered;
- a track that ends inside the tracker (a hadronic interaction, a decay) has a smaller T and gets less noise per layer,
  as the formula says for its radiation lengths; its pulls stay wider than 1 for other reasons (the q/p pulls of the
  protons of 750 MeV are 1.11 with T per track, 1.08 with T fixed at 0.62);
- the slopes and q/p get independent noise: the correlation between the scattering angle and the energy lost in the
  same collisions is neglected;
- the Highland formula is accurate to 11% or better for 1e-3 < T < 100 (reference [4]).

## Material effects

**Definition.** The material is a sequence of thin layers perpendicular to z. The overload
`propagate(state, z_target, hyp, probe, material, traversed_radiation_lengths, config)` crosses the layers between the
two planes. At the centre of each layer the mean energy loss changes q/p, and multiple scattering and the fluctuations
of the energy loss add the noise Q of [Process noise matrix Q](#process-noise-matrix-q), with the radiation lengths T
traversed by the track, `traversed_radiation_lengths`. `session::propagate(state, z_target, hyp, material)` calls it
with the field probe and the settings of the session and the radiation lengths of this propagation in that material;
`session::propagate(state, z_target, hyp)` with the material of the session.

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

**Algorithm.** For each layer, in order: field propagation to the centre of the layer ([Propagator f](#propagator-f)),
then `material_step()` with the traversed radiation lengths. After the last layer, field propagation to z_target. With
F_f the Jacobian of a field step and F_m the one of a material step:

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

**Material step.** `material_step(par, layer, hyp, eta, traversed_radiation_lengths)`. The momentum is
p0 = |q| / |q/p| and E0 = sqrt(p0^2 + m^2).
The energy after the layer solves the implicit midpoint equation

```
E1 = E0 - eta Delta s dE/dx(Em),    Em = (E0 + E1) / 2
```

by fixed-point iteration (`implicit_midpoint_energy()`), starting from the explicit step and stopped when two
successive iterates differ by less than 1e-14 E0. It converges when the contraction factor Delta s |f'| / 2 at the
solution is below 1 (f' = d(dE/dx)/dE): in a few iterations for thin layers (3 for a 1 GeV/c muon and 7 for a
500 MeV/c proton in 4 mm of graphite). Near the end of the range it converges slowly: the explicit start overshoots,
and the contraction factor is then about 0.56 (52 iterations for a 100 MeV/c proton gaining energy through 4 mm of
graphite). The iteration is capped at 200 iterations, well above the 126 measured at most in the fits of all the gun
samples; if the cap is ever reached the step fails as for a particle that stops (no result, and a debug message), and
a non-converged energy is never used. Should that happen, the remedy is a Newton step that uses the derivative of
dE/dx already computed for the Jacobian. The scheme is symmetric: losing and then gaining the energy in the same layer
gives back E0 to the precision of the iteration, so a forward and a backward propagation are inverse to each other.
The new q/p is sign(q) |q| / p1. theta0 ([Process noise matrix Q](#process-noise-matrix-q)) and the noise of q/p
([Energy-loss fluctuations](#energy-loss-fluctuations)) use the momentum at Em. The time is not changed by the step. A
straight track (q/p = 0) is unchanged and gets no noise.

The step is computed for each component of the energy-loss model and the results are reduced to one Gaussian
([Mixture of energy-loss components](#mixture-of-energy-loss-components)). Every particle supported today has one
component, so `material_step()` returns the step described here, unchanged.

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

**Charge.** |q| enters four times: in the momentum p = |q| / |q/p|, as the factor |q| of Highland (q^2 in its
logarithm), as the factor q^2 of Bethe-Bloch and as the factor q^2 of xi.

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
`density_effect_delta()`, `bethe_bloch()`, `max_energy_transfer()`, `landau_xi()`, `bohr_energy_variance()`,
`ionisation_energy_loss()`, `energy_loss_sign()` and `material_step()`, which take a `sand::material_layer`, and the
constants `s_bethe_k` and `s_highland_*`; the output of `material_step()` is `material_effects` (`par`, `F`, `noise`,
`energy_change`, `energy_variance`). The mixture and its reduction are described in
[Mixture of energy-loss components](#mixture-of-energy-loss-components). The overload of `propagate()` is in `propagator.cpp`, the
one of `session::propagate()` in `session.cpp`. `material_step()` throws `std::invalid_argument` for a hypothesis
lighter than `s_min_heavy_particle_mass`, as `propagate()` with material, and for traversed radiation lengths that
are negative or not finite (`check_traversed_radiation_lengths()`).

**Approximations.**

- thin layers: energy loss and scattering at the centre of the layer, with the slopes there. The path in the layer is
  straight, Delta s = Delta z |v|;
- energy-loss fluctuations as a Gaussian noise with the Bohr variance: the Landau tail of thin layers is not modelled,
  and the variance of the whole track is the sum of those of the layers;
- Bethe-Bloch without shell corrections and higher-order terms. The PDG parameters of delta are fitted separately in
  each range of X, so delta has a small step at X = x0 for conductors (about 0.01 in graphite, 0.1% of dE/dx near
  beta gamma = 1);
- below the validity range of the formula the bracket can be negative. A non-positive dE/dx is a stopped particle.

### Energy-loss fluctuations

The energy lost in a layer fluctuates around the mean of Bethe-Bloch. Its variance var(E) enters the noise of q/p
([Process noise matrix Q](#process-noise-matrix-q)):

```
Q(q/p, q/p) = (d(q/p)/dE)^2 var(E),    d(q/p)/dE = -q E / p^3      (q signed)
```

with E, p and var(E) at the midpoint energy Em of the step. Em is the same whether the layer is crossed along or
against the motion, so the forward filter and the backward fit (and the smoother) add the same noise: against the
motion the mean loss is given back, the noise is still added.

**Model.** var(E) is the Bohr variance (reference [4], section "Fluctuations in energy loss"; reference [9]):

```
var(E) = xi Tmax (1 - beta^2 / 2)
xi     = (K / 2) q^2 <Z/A> rho Delta s / beta^2
```

with K and Tmax of the Bethe-Bloch formula ([Material effects](#material-effects)) and Delta s the path in the layer.
It is the variance of the loss to free electrons with the Rutherford cross section of a spin-1/2 particle, from zero
to Tmax; Geant4 uses the same width (`G4UniversalFluctuation::Dispersion()`, with the production cut equal to Tmax).
There are no empirical constants: K is `s_bethe_k`, me is `CLHEP::electron_mass_c2`.

The shape of the distribution depends on kappa = xi / Tmax. For the slow protons that stop in the tracker kappa is
large (about 100 at 10 MeV of kinetic energy) and the distribution is close to a Gaussian with this variance. For muons
and pions of 0.5-2 GeV/c in a layer of a few millimetres kappa is 1e-4 to 1e-2 and the distribution is a Landau: a
narrow core of width about 4 xi and a long tail of rare collisions near Tmax, which dominate the variance. Those
collisions produce delta electrons that leave the track and change its momentum, so they are part of the noise of
q/p. The Kalman filter uses only the variance: the tail is not modelled.

**Choice of the model.** Three models of var(E) were compared, with the mean loss unchanged, on the particle-gun samples
([Energy-loss fluctuations in the fits](validation.md#energy-loss-fluctuations-in-the-fits)):

- Bohr, as above;
- the Gaussian with the full width at half maximum of the Landau-Vavilov distribution, sigma = 4 xi / (2 sqrt(2 ln 2))
  = 1.70 xi, as in ACTS (reference [8], `computeEnergyLossLandauSigma()`; the factor 4 xi is from reference [4],
  figure of the straggling in silicon);
- the smaller of the two, since each is the width of the distribution in its own regime.

With the Landau width the noise of muons and pions is negligible (sigma about 70 keV per 5 mm layer, against about 1-3
MeV with Bohr) and their q/p pulls do not change. For the stopping protons it is about 15 times the Bohr width at 10
MeV: their q/p errors become too large (pull widths 0.20 and 0.87 at 100 and 200 MeV against the motion), and the bias
of the protons of 100 MeV along the motion grows from +6.6% to +6.8%. The minimum is the Landau width for muons and
pions and the Bohr variance for the stopping protons, so for muons and pions it gives the pulls of no noise. The Bohr
variance narrows the q/p pulls of the muons from 1.21-1.26 to 1.18-1.23 and those of the pions slightly, with fewer
beyond 3 sigma, and brings the q/p pulls of the stopping protons fitted against the motion from 5.5 and 10.3 to 0.48 and
1.45; the momentum bias and resolution of every sample change by at most 0.04 percentage points. It is the model of the
library.

**Implementation.** `ionisation_energy_loss(p, hyp, layer, length)` returns the ionisation term of the energy-loss
model, `energy_loss { rate, variance }`: the mean dE/dx (`bethe_bloch()`) and var(E) (`bohr_energy_variance()`, from
`landau_xi()` and `max_energy_transfer()`). `material_step()` integrates the rate and puts the variance in the noise;
`material_effects::energy_variance` is the var(E) used. The other energy-loss processes, such as the bremsstrahlung of
electrons (issue [174](https://baltig.infn.it/dune/sandreco/-/issues/174)), enter as components of a mixture
([Mixture of energy-loss components](#mixture-of-energy-loss-components)).

### Mixture of energy-loss components

The energy-loss model of a layer is a weighted mixture of components; the material step computes the effect of each
component on the state, and the propagator uses their reduction to one Gaussian. Every particle supported today
(muons, pions, kaons, protons, nuclei) has one component of weight 1, the ionisation of
[Energy-loss fluctuations](#energy-loss-fluctuations): the mixture is the step of
[Material effects](#material-effects), and the results of the library are the same, bit for bit, as without it. The
mixture is there so that the bremsstrahlung of electrons (issue [174](https://baltig.infn.it/dune/sandreco/-/issues/174))
and a Gaussian-sum filter can be added without changing the material step, the propagator or the filter. Until then
`energy_loss_model()` rejects electrons and positrons, as every hypothesis lighter than `s_min_heavy_particle_mass`
([Supported particle hypotheses](usage.md#supported-particle-hypotheses)).

**Components.** A component (`energy_loss_component`) has a weight and a kept fraction; the ionisation is the same
for all components and the material step applies it to each:

- the ionisation (`ionisation_energy_loss()`, `energy_loss { rate, variance }`) is integrated through the layer with
  the implicit midpoint, and its variance gives the noise of q/p at the midpoint energy Em, as in
  [Material effects](#material-effects);
- the kept fraction z (`kept_fraction`, mean of z, and `kept_fraction_variance`, var(z); 1 and 0 by default) is a
  discrete loss, E_out = z E_in: along the motion it multiplies the energy Ec left after the ionisation,

```
eta = +1:   Ec = E0 - Delta s dE/dx(Em),    Em = (E0 + Ec) / 2,    E1 = z Ec
eta = -1:   Ec = E0 / z,                    E1 = Ec + Delta s dE/dx(Em),    Em = (Ec + E1) / 2
```

  Against the motion the energy is first divided by z and the ionisation loss is then given back, so that a forward
  and a backward step through the layer are inverse to each other, as for the ionisation alone. The noise of z is
  var(E) = Ec^2 var(z) on the energy that z multiplies: along the motion it is added on E1, Q(q/p, q/p) +=
  (d(q/p)/dE (E1))^2 Ec^2 var(z); against the motion it is var(E0 / z) = E0^2 var(z) / z^4 on Ec, carried to E1 by
  dE1/dEc. In the Jacobian, dE1/dE0 and dE1/d(Delta s) of the continuous part are multiplied by z along the motion,
  and dE1/dE0 is divided by z against it.

The components of a Bethe-Heitler mixture differ only in the weight and in z, which is why a component carries no
continuous loss of its own. Multiple scattering is the same for all components: theta0 at the mean of the midpoint
energies Em of the components that do not stop, weighted by their weights (for one component, its own Em).

**Processes.** The model of the layer is `energy_loss_model(hyp, layer, length)`. The ionisation is not a component:
it is applied to every component. Today the model is one component of weight 1 and z = 1, the ionisation alone; for
electrons and positrons issue 174 returns the components of the bremsstrahlung, each with the ionisation. There is no
other discrete process, so there is no combination of mixtures.

**Capacity.** The mixtures (`energy_loss_mixture`, `material_mixture`) are `boost::container::static_vector` of
capacity `max_energy_loss_components` = 6, with the storage inside the object: a layer crossed allocates nothing on
the heap. 6 is the largest Bethe-Heitler mixture issue 174 needs (the Gaussian-mixture approximations of the
Bethe-Heitler distribution used by Gaussian-sum filters have up to 6 components). A component is added with
`add_component()`: a seventh throws `std::length_error`. Past the capacity, `push_back()` and the construction from a
list throw the `std::bad_alloc` of Boost.

**Reduction.** `reduce_material_mixture()` collapses the effects of the components to one, by moment matching. The
components that stop in the layer are dropped and the weights w_k of the others renormalised to sum to 1; if all stop,
there is no result, and the propagation fails as for a particle that stops today. Then

```
q/p             = sum_k w_k (q/p)_k
Q               = sum_k w_k Q_k,    Q(q/p, q/p) += sum_k w_k ((q/p)_k - q/p)^2
F               = sum_k w_k F_k
energy_change   = sum_k w_k dE_k
energy_variance = sum_k w_k var_k + sum_k w_k (dE_k - energy_change)^2
```

The other parameters are the same for all components. The mean and the variance of q/p are those of the mixture. The
mean Jacobian is exact for one component and the standard approximation of the Gaussian-sum filters otherwise (it is
not the derivative of the mean when the weights depend on the state). With one component left, the reduction returns
it unchanged, without arithmetic, so the results of today do not change.

**Bremsstrahlung and Gaussian-sum filter.** Issue [174](https://baltig.infn.it/dune/sandreco/-/issues/174) adds a
bremsstrahlung process for electrons and positrons in `energy_loss_model()`, with the ionisation applied to each of
its components:

- as one Gaussian, a component with a kept fraction of mean and variance those of the Bethe-Heitler distribution of z
  for t = Delta s / X0; the reduction is then the single-Gaussian electron model;
- as a mixture, the Bethe-Heitler distribution approximated by at most 6 Gaussians in z (weights, means and
  variances, as functions of t), each one a component.

In both cases the material step, its output and the propagator are unchanged: the propagator, and therefore the
filter, the smoother and the DAF, use the reduced effects. A Gaussian-sum filter (step 33 of the plan) will instead
call `material_step_mixture()` and keep one Kalman filter per component, with the weights of the components.

**Implementation.** `material.hpp`, `material.cpp`: `energy_loss_component`, `energy_loss_mixture`,
`max_energy_loss_components`, `add_component()`, `energy_loss_model()`, `material_step_mixture(par, layer, hyp,
eta, model, traversed_radiation_lengths)`, whose output is a `material_mixture` of `material_component` (`weight`, and
`effects`, empty if the component stops), and `reduce_material_mixture()`. `material_step(par, layer, hyp, eta,
traversed_radiation_lengths)` is the reduction of `material_step_mixture()` with `energy_loss_model()`. Electrons and
positrons have, like the other particles, the ionisation component only: nothing rejects them, and their results are not
physical (no bremsstrahlung, and the Bethe-Bloch formula of heavy particles).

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
  direction is chosen by the caller. Issue [169](https://baltig.infn.it/dune/sandreco/-/issues/169).
- Energy-loss fluctuations ([Energy-loss fluctuations](#energy-loss-fluctuations), issue
  [170](https://baltig.infn.it/dune/sandreco/-/issues/170)): a Gaussian noise with the Bohr variance. The excess of
  the q/p pulls of muons and pions over 1 came mostly from the logarithm of the Highland formula taken per layer,
  replaced by the logarithm on the radiation lengths traversed by the track (issue
  [185](https://baltig.infn.it/dune/sandreco/-/issues/185),
  [Highland on the traversed radiation lengths](validation.md#highland-on-the-traversed-radiation-lengths)). For the
  stopping protons fitted against the motion the study of issue 170, before issue 185, found q/p errors too large at
  100 MeV (pull width 0.48) and slightly small at 200 MeV (1.45), with tails beyond 3 sigma in 10-12% of the fits; the
  Landau tail is not modelled (a Gaussian-sum filter would).
- Electrons and positrons: outside the model (Moller and Bhabha ionisation, bremsstrahlung, issue
  [174](https://baltig.infn.it/dune/sandreco/-/issues/174)), which is ready for them as a mixture of components
  ([Mixture of energy-loss components](#mixture-of-energy-loss-components)). Until then they are rejected with
  `std::invalid_argument`: by PDG code (11, -11) in `hypothesis_from_pdg()`, and in the core for any hypothesis lighter
  than `s_min_heavy_particle_mass` = 10 MeV, at the entry of `daf_fit()` and of `propagate()` with material and in
  `energy_loss_model()` and the material steps ([Supported particle hypotheses](usage.md#supported-particle-hypotheses)).
- Field map: the field comes from `sand::geoinfo` ([Units, frame and field](conventions.md#units-frame-and-field)). A
  non-uniform map will be another type of `sand::magnetic_field`, read through the same `sand::field_probe`. The
  bias of dy in the comparison with the edep-sim truth ([Open: the dy bias](validation.md#open-the-dy-bias)) will be
  revisited with it.
- Material between the stations: not described by `"stations"` ([Material models](#material-models)). Along z it is
  only the air of the gaps between supermodules (0.00033 X0 over the tracker); outside the extent of the stations
  there are the graphite frames of the supermodules, where `"stations"` keeps the station layers. The wires of the
  drift planes are not in the layers either: 0.0016 X0 per station on average, 13% of the X0 and 1.1% of the mean
  energy loss of a track ([Material scan and Highland per layer](validation.md#material-scan-and-highland-per-layer)).

References [3], [4], [6], [7], [8] and [9] are listed in [References](README.md#references).
