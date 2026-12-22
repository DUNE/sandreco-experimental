# Kalman filter: conventions

The conventions shared by all the pages of the Kalman filter library: units, frame and field, the notation and its
symbols, the state vector with its covariance, and the relation of the state to the helix parametrisation of other
SAND track fits. The other pages link here instead of repeating them.

## Units, frame and field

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
description ([State x and covariance C](#state-x-and-covariance-c)).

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
g/cm3 and mol/g, as in the PDG tables ([Material effects](propagation.md#material-effects)).

## Notation

The formulas are plain text, so that they read the same in GitLab and in Doxygen: `a . b` is the scalar product,
`a x b` the vector product, `|a|` the norm, `M^T` the transpose, `M^-1` the inverse. Each symbol has one meaning in the
pages of the library and in the Doxygen documentation; subscripts of more than one character are in braces (`x_{k|k}`), and
a subscript makes a different symbol (`v` and `v_d`). The state vector always has a plane label or an argument
(`x_{k|j}`, `x(z)`), the coordinate x never. In the "Dimension" column n is a column vector with n components, n x m a
matrix (H is 1 x 6, a row) and an empty cell a scalar; "Name in the code" gives a struct member (`prediction::H`) or a
local variable followed by its function (`S` (`update()`)). The table lists the symbols used in more than one page;
the others are defined where they appear.

| Symbol | Meaning | Unit | Dimension | Name in the code |
|--------|---------|------|-----------|------------------|
| x, y, z | global coordinates; z is also the independent variable and labels the planes | mm | | `state::par[X]`, `state::par[Y]`, `state::z` |
| tx, ty | slopes dx/dz, dy/dz | | | `state::par[TX]`, `state::par[TY]` |
| q, \|q\| | charge, in units of e; its absolute value, part of the particle hypothesis | e | | sign: `state::charge()`; `particle_hypothesis::abs_charge` |
| p, p_{perp} | momentum, p = \|q\| / \|q/p\|; its component perpendicular to the field | MeV | | `momentum(state, particle_hypothesis)`; — |
| q/p | charge over momentum | 1/MeV | | `state::par[QOP]` |
| t | time at which the track crosses a plane | ns | | `state::par[T]` |
| m | mass of the particle hypothesis | MeV | | `particle_hypothesis::mass`; argument `hyp` of `propagate()`, from `hypothesis_from_pdg()` (bridge) |
| beta, E | velocity over c; energy | MeV (E) | | 1/beta: `g` (`detail::derivatives()`) |
| c, kappa | `CLHEP::c_light`; curvature constant `CLHEP::c_light * CLHEP::tesla` | mm/ns, MeV/(mm T) | | `CLHEP::c_light`; `kappa` (`propagator.cpp`) |
| B = (Bx, By, Bz) | magnetic field | T | 3 | `sand::dir_3d`, from `sand::field_probe::field_at()` to `detail::derivatives()` |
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
| n = (-uy, ux) | in-plane unit normal to the wire | | 2 | `wire_geometry::normal()` |
| d | signed distance of closest approach between track and wire | mm | | output `d` of `detail::wire_distance()` |
| L | distance from W0 of the point of the wire closest to the track | mm | | output `L` of `detail::wire_distance()` |
| side | left-right hypothesis, +1 or -1 | | | argument `side` of `wire_time()`; `wire_side()` for the side of a state |
| v_d, v_w | drift velocity; signal speed along the wire | mm/ns | | `reco_calibration::drift` (`drift_model::velocity`), `reco_calibration::wire_velocity` |
| t0_offset | fixed electronics offset | ns | | `reco_calibration::t0_offset` |
| t_{TDC} | TDC time | ns | | `prediction::value` of `wire_time()`; argument `measured` of `update()` |
| sigma_t, sigma_{TDC}, sigma_x | total time resolution (`time_resolution`); TDC resolution; intrinsic spatial resolution | ns, ns, mm | | `reco_calibration::time_resolution`; `sigma_tdc` of the fast digitizations; — |
| h_k | measurement prediction on plane k: the predicted value as a function of the state | | 6 -> 1 | `wire_time()`, `wire_position()` |
| measured, predicted | measured value; value predicted by a measurement model, h_k(x) | | | argument `measured` of `update()`; `prediction::value` |
| H, H_k | projection matrix: derivative row d(predicted)/dx of a measurement model; on plane k | | 1 x 6 | `prediction::H` (`row_t`, stored as a 6-vector) |
| V, w, w_i | measurement variance (`reco_calibration::time_variance()` for `wire_time`); weight of the measurement; in the deterministic annealing filter, weight of candidate i of a site | | 1 x 1; scalar | arguments `variance` and `weight` of `update()`; `daf_result::weights` |
| r, S, K | residual; its variance; Kalman gain | | scalar; scalar; 6 | `update_result::residual`; `S` (`update()`); `K` (`update()`) |
| chi2 | chi2 increment of a measurement | | | `update_result::chi2` |
| I | identity matrix | | 6 x 6 | `ROOT::Math::SMatrixIdentity` |
| G_k | smoother gain on plane k | | 6 x 6 | `Gk` (`smooth()`) |
| T | annealing temperature of the deterministic annealing filter | | | `daf_config::temperatures` |
| chi2_cut | cutoff chi2 of the weights of the deterministic annealing filter | | | `daf_config::chi2_cut` |
| ndf | number of degrees of freedom of a fitted track: the sum of the weights minus 6 | | | `daf_result::ndf` |

## State x and covariance C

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
from outside ([Measurement prediction h](measurement_update.md#measurement-prediction-h), "Two measurement models"). The track t0, in the sense used by the reconstruction, is the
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
depends on q/p only ([Propagator f](propagation.md#propagator-f)), so the state describes the trajectory of a particle of any charge. The momentum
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
it is an argument of `propagate()` and `session::propagate()`, and `momentum()` and the material functions ([Material effects](propagation.md#material-effects)) take it too. |q| > 0 and m >= 0 are a
precondition of the core, which does not check them: in a job every hypothesis comes from `hypothesis_from_pdg()`
(below), which checks both, and the seeds use a constant with |q| = 1 and m = 0 (`static_assert`).

In a job the hypothesis of a species comes from the bridge: `hypothesis_from_pdg(particle_table, pdg)`
(`kalman_bridge/hypothesis.hpp`) reads `sand::particle_table`, with m = `particle_table::mass()` (MeV) and |q| =
|`particle_table::charge()`| (e). It throws `std::invalid_argument` for a code that is not in the table, for a neutral
particle, for a negative mass, and for electrons and positrons until their energy-loss model exists ([Supported particle hypotheses](usage.md#supported-particle-hypotheses)). The table copies ROOT's, which has no nuclei: the alpha (1000020040) and the other
light nuclei come from the extra table `particle_table/light_nuclei.json` (key `extra_table` of
`sand::particle_table`). Tests and standalone tools build the `particle_hypothesis` directly.

**Straight tracks.** A straight track has q/p = 0. `momentum()` returns `HUGE_VAL` for it and `state::charge()`
returns 0; its time of flight is described in [Propagator f](propagation.md#propagator-f).

**Implementation.** `state.hpp`: struct `state` (`z`, `par`, `cov`, `direction`, and the helpers `charge()`,
`direction_cosines()`), the free function `momentum()`, the index enum `par` and the matrix types `vector_t`,
`matrix_t`, `sym_matrix_t`, `row_t`. `particle.hpp`: `particle_hypothesis`. Bridge: `kalman_bridge/hypothesis.hpp`,
`hypothesis.cpp`: `hypothesis_from_pdg()`.

## Relation to the helix parametrisation

Other SAND track fits describe a track in a uniform field along x by the helix parameters (x, y, 1/R~,
tan lambda_dip, phi_h) (phi_h is called phi in those fits; the subscript keeps it apart from the right-hand side phi of
[Propagator f](propagation.md#propagator-f)). Below are their relations to the [state](#state-x-and-covariance-c).

**Helix.** Take the field B = (Bx, 0, 0) with Bx > 0, as in SAND. The bending plane is (z, y). From the equation of
motion of [Propagator f](propagation.md#propagator-f), dtau/ds = kappa (q/p) (tau x B) with tau x B = (0, tau_z Bx, -tau_y Bx): the transverse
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
with sin phi_h = 0, where the track is parallel to the planes ([State x and covariance C](#state-x-and-covariance-c)).

**Charge over momentum.** From p cos lambda_dip = kappa |q| Bx R, with q in units of e:

```
q/p = sign(q) |q| cos(lambda_dip) / (kappa |q| Bx R) = cos(lambda_dip) (1/R~) / (kappa Bx)
```

|q| cancels: the helix fixes q/p, not p, as the curvature of [Propagator f](propagation.md#propagator-f) depends on q/p only. The momentum then needs
the particle hypothesis, p = |q| / |q/p| ([State x and covariance C](#state-x-and-covariance-c)).

**Inverse relations.** From a state (with sign(q) = sign(q/p)):

```
tan(lambda_dip) = sigma tx / sqrt(1 + ty^2)
phi_h           = atan2(-sign(q) sigma, sign(q) sigma ty)
1/R~            = (q/p) kappa Bx / cos(lambda_dip)
```

**Path length in a layer.** Since ds/dz = sigma |v| ([Propagator f](propagation.md#propagator-f)), a layer of thickness Delta z (small enough for v to
be constant across it) is crossed over the path length (Delta l in the helix fits)

```
Delta s = |Delta z| |v|,    |v| = sqrt(1 + tx^2 + ty^2) = 1 / (cos(lambda_dip) |sin phi_h|)
```

the last form from 1 + tan^2(lambda_dip) / sin^2(phi_h) + cot^2(phi_h) = (1 + tan^2(lambda_dip)) / sin^2(phi_h).
Between two points of the helix the path length is R |phi_{h1} - phi_{h0}| / cos(lambda_dip).

**Covariance update.** The helix fits update the covariance in the information form, equivalent to the Joseph form of
this library for the optimal gain ([Equivalent forms of the covariance update](measurement_update.md#equivalent-forms-of-the-covariance-update)).

The relations above are checked by `helix_parametrisation` ([Tests](validation.md#tests)).
