# Kalman filter: tests and validation

Every test and study of the Kalman filter library, described once: the ctest tests, the manual checks, the
propagator against the edep-sim truth of the particle-gun samples, with and without the material of the stations,
the toy fits and the deterministic annealing filter on toy tracks. The other pages link here for the numbers.

## Tests

All are run by ctest. The table lists them by the page and section they check.

- Core, `tests/standalone/kalman/`, executables `kalman_propagator`, `kalman_material`, `kalman_filter`,
  `kalman_session` and `kalman_daf`. They link `sand_tracker_kalman_engine`, the target of the whole library, and use
  only the core: no geometry, no particle table. The field is a `sand::uniform_field` (or, for
  `fourth_order_in_non_uniform_field`, a test class derived from `sand::magnetic_field`) read through a
  `sand::field_probe`. The material is a `sand::fixed_material_budget` of graphite layers, with the PDG properties and
  Sternheimer parameters of graphite, read through a `sand::material_probe` (both kept by the helper `fixed_material` of
  `kalman_test_helpers.hpp`). The hypotheses are built by hand in `kalman_test_helpers.hpp` (muon mass from the PDG 2024
  review, proton from CLHEP, alpha from CODATA 2022), and so is the full `daf_config` of the tests (`standard_daf()`).
  The toy of `kalman_daf` (detector, tracks, seeds, statistics of a sample) is in `kalman_daf_toy.hpp`, shared with the
  manual study `daf_toy_study`.
- Engine layer, standalone, `tests/standalone/kalman_engine/`, executables `kalman_engine` and
  `kalman_engine_no_field`: the cases that stop a job (configuration errors, `sand::geoinfo` without a field), and in
  `kalman_engine` the material of the stations (`station_material_budget` and the `"stations"` material model). Each
  builds a ufw context with the test geometry of the image (drift chambers, 645 station layers); `kalman_engine` has
  `sand::material_table` in its globals.
- Engine layer in a job: the framework test `042_kalman_engine` (`tests/framework/042_kalman_engine.json`, module
  `sand::test::kalman_engine` in `042_modules/`), with `sand::geoinfo` (uniform 0.6 T along x), `sand::particle_table`
  with the light nuclei and the engine with the `"none"` material model. The session is a member of the module, kept across the events.
- Bridge, standalone, `tests/standalone/kalman_bridge/`, executables `track_conversion` (the conversions to
  `sand::tracker::track` and `add_hypothesis_fit()`, on constructed tracks; every status of the DAF with its stored
  value; the layout of the stored state, element by element, and its round trip bit for bit) and `hypothesis`
  (`is_electron()`); they use the bridge and the core of `sand_tracker_kalman_engine`, no geometry. `kalman_wire` checks
  `to_wire_geometry()` and `make_located_hit()` on the drift geometry of the image, with `sand::geoinfo` (the wire, the
  hit and the place, field by field). The quality of a seed, `seed_quality` in `tests/standalone/seeding/`, links the
  seed library (`sand_tracker_seeding`), which holds it.
- Material types, `tests/standalone/material/`, executable `material_types` (links only `sand_material`): the
  interval of the layers, the fixed budget and the probes. `material_table` and the framework test
  `043_material_table` check `sand::material_table`; they are described in the README of the material component.
- Tracks from the truth: the standalone test `tracker_mc_truth` (`tests/standalone/mc_truth/`, links only
  `sand_tracker_mc_truth`) checks the truth of the digits and of the particles on constructed data; the framework test
  `506_tracker_ideal_tracks` (`tests/framework/506_tracker_ideal_tracks.json`, check module
  `sand::test::ideal_tracks_check` in `506_modules/`) runs `drift_fast_digi`, `tracker_hit_builder` and
  `tracker_ideal_tracks` with the `"stations"` model on the test events of the image.

| Page and section | Test | Executable | What it checks |
|---------|------|------------|----------------|
| [State x and covariance C](conventions.md#state-x-and-covariance-c) | `check_hypotheses` | `042_kalman_engine` | `hypothesis_from_pdg` against `sand::particle_table`: mass, \|q\| = 1 for the charged leptons, pions, kaons and protons, the alpha of the extra table (\|q\| = 2, CODATA mass); exception for an unknown code and for neutral particles. |
| [State x and covariance C](conventions.md#state-x-and-covariance-c) | `state_accessors` | `kalman_propagator` | The named accessors `x()`, `y()`, `tx()`, `ty()`, `qop()`, `t()` and `position()` read `par` and `z`, bit for bit. |
| [State x and covariance C](conventions.md#state-x-and-covariance-c) | `massless_hypothesis` | `kalman_propagator` | `propagate()` accepts a massless hypothesis (\|q\| > 0 and m >= 0 are a precondition, guaranteed by `hypothesis_from_pdg()`, which `042_kalman_engine` checks). |
| [Propagator f](propagation.md#propagator-f) | `helix_in_uniform_field` | `kalman_propagator` | Helix in a uniform field against the analytic solution: radius R = p_{perp} / (kappa \|q\| B), time of flight with the muon mass. |
| [Propagator f](propagation.md#propagator-f) | `alpha_time_of_flight_and_momentum` | `kalman_propagator` | An alpha (\|q\| = 2) against the exact kinematics: radius, time of flight with 1/beta = sqrt(1 + m^2/p^2), momentum \|q\| / \|q/p\| ([State x and covariance C](conventions.md#state-x-and-covariance-c)), and the same time of flight as a unit charge of mass m/2. |
| [Propagator f](propagation.md#propagator-f) | `round_trip` | `kalman_propagator` | Propagation forward and back to the start plane. |
| [Propagator f](propagation.md#propagator-f) | `backward_moving_particle` | `kalman_propagator` | A particle moving towards smaller z (direction -1, [State x and covariance C](conventions.md#state-x-and-covariance-c)). |
| [Propagator f](propagation.md#propagator-f) | `fourth_order_in_non_uniform_field` | `kalman_propagator` | Fourth-order convergence in a non-uniform field (a test class derived from `sand::magnetic_field`): the error ratio when the step is halved is about 16; it is 4 if stage 3 reuses the field of stage 2. |
| [Propagator f](propagation.md#propagator-f) | `straight_track_time_independent_of_mass` | `kalman_propagator` | Straight track (q/p = 0, [State x and covariance C](conventions.md#state-x-and-covariance-c)) with a time of flight independent of the mass. |
| [Propagator f](propagation.md#propagator-f) | `settings_are_required` | `kalman_propagator` | Unset or non-positive propagation settings fail `check(const propagator_config&)`, naming the key ([Configuration](usage.md#configuration)). |
| [Propagation matrix F](propagation.md#propagation-matrix-f) | `derivatives_vs_finite_differences` | `kalman_propagator` | Every element of A = dphi/dx against central differences of phi, on 200 random states (general field, both directions, muon, alpha and proton), and the zero elements exactly zero. |
| [Propagation matrix F](propagation.md#propagation-matrix-f) | `jacobian_vs_finite_differences` | `kalman_propagator` | The integrated F against finite differences, in both directions. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `path_length_and_noise` | `kalman_material` | Delta s = Delta z \|v\| and the slope elements of Q; all the other elements exactly zero. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `highland` | `kalman_material` | theta0 of a 1 GeV/c muon through 1% of X0: 1.12e-3 within 1%. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `highland_on_the_traversed_radiation_lengths` | `kalman_material` | 60 layers of graphite, gas and Mylar of different thicknesses, crossed with slopes: for constant momentum the squares of the angles of the layers with the logarithm on their total radiation lengths T add up to the square of the angle of the whole T (1e-12 relative), for a muon, a proton and an alpha at 150, 1000 and 8000 MeV/c; with T = 0 or T below the thickness of the layer, the angle of the layer alone (T = its own L/X0), bit for bit; a thicker track, a larger angle. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `traversed_radiation_lengths_checks` | `kalman_material` | Negative, infinite or NaN traversed radiation lengths rejected with `std::invalid_argument` by `material_step()`, `material_step_mixture()`, `check_traversed_radiation_lengths()` and `propagate()` with material, also when no layer is crossed; zero accepted. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q), [Material effects](propagation.md#material-effects) | `hand_sum_along_z`, `inclined_line`, `no_layer`, `both_directions`, `start_is_the_position`, `override_and_unbound` | `material_types` | `sand::material_budget::radiation_lengths()`, the T of the Highland formula: the hand sum of thickness / X0 along z for both directions of motion, an inclined line with the factor sqrt(1 + tx^2 + ty^2), zero without layers, the same value from either plane, the position passed unchanged to `crossed_layers()` as the start of the line (a layer upstream of it not counted), an override returned by the probe, an unbound probe that throws (1e-14 relative). |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q), [Material effects](propagation.md#material-effects) | `alpha_charge` | `kalman_material` | An alpha (\|q\| = 2): Highland against the formula written out with \|q\| = 2 and 1; Bethe-Bloch 4 times the unit charge of the same mass and momentum, and against the formula written out with the PDG constants; `material_step()` with p = \|q\| / \|q/p\|: energy loss, new q/p and noise. |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q), [Material effects](propagation.md#material-effects) | `toy_pulls` | `kalman_material` | 2000 toy muons of 1 GeV/c and 2000 protons of 600 MeV/c through ten 4 mm graphite layers in 0.6 T, scattered at each layer with theta0 (the logarithm on the radiation lengths of the ten layers along the straight line of the start, `radiation_lengths()` of the material probe, in the toy and in the propagation) and given a Gaussian energy loss with the variance of the step: pulls of x, y, tx, ty and q/p at the end with means within 0.06 of 0 and widths between 0.95 and 1.04 (limits 0.1 and 0.9-1.1). Without the fluctuations, in the toy and in the fit, the q/p pull widths are 0.96 and 0.99: the check verifies the consistency of the noise with the simulated fluctuations, not the choice of the model. |
| [Material effects](propagation.md#material-effects) | `bethe_constant_vs_pdg` | `kalman_material` | K derived from CLHEP against the PDG value 0.307075 MeV cm^2/mol, within 2e-6 relative. |
| [Material effects](propagation.md#material-effects) | `bethe_bloch_graphite` | `kalman_material` | Muon in graphite against the PDG table (0.2%) and, without density effect, against the formula evaluated independently (0.01%). |
| [Material effects](propagation.md#material-effects) | `density_effect_parametrisation` | `kalman_material` | Sternheimer delta: zero when not set, continuous at x1, logarithmic above, positive below x0 for a conductor. |
| [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations) | `energy_loss_variance_vs_formula` | `kalman_material` | Tmax, xi and the Bohr variance against the formulas written out with the PDG constants (within 1e-5 relative), for a muon at 0.2, 1 and 3 GeV/c and a proton at 150, 450 and 1100 MeV/c (kappa from 1e-4 to 100); xi of an alpha is 4 times that of a unit charge; no fluctuations over a zero length. |
| [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations) | `material_step_qop_noise` | `kalman_material` | Muon and proton, both charges: `energy_variance` and Q(q/p, q/p) of `material_step()` against (d(q/p)/dE)^2 var(E) at the midpoint energy (1e-10 relative); the other elements of Q are the scattering noise, bit for bit; a straight track gets no noise. |
| [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations) | `qop_variance_after_a_layer` | `kalman_material` | Through `propagate()` with one layer: var(q/p) on the end plane minus the Jacobian propagation of the input covariance equals the q/p noise of the layer (1e-6 relative). |
| [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations), [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `qop_noise_both_directions` | `kalman_material` | A layer crossed along and then against the motion: the same positive q/p noise and the same scattering noise on the slopes in both steps (1e-10 relative); through `propagate()`, for both directions of motion, the forward and the backward propagation add the same var(q/p). |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `one_component_is_the_identity` | `kalman_material` | Muon, proton and alpha, both directions: one component of weight 1, z = 1 and var(z) = 0; the reduction and `material_step()` return it bit for bit; a stopping proton gives no effects and no result. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `reduction_moments` | `kalman_material` | Two and three synthetic components against the moment formulas written out in the test (q/p, Q, F, energy change and variance), within a few roundings. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `reduction_drops_stopped_components` | `kalman_material` | A stopped component dropped with the weights of the others renormalised; one left returned bit for bit; all stopped, no result. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `reduction_checks_input` | `kalman_material` | Empty mixture, weights not positive or NaN, components differing in a parameter other than q/p: `std::invalid_argument`. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `two_components_through_a_layer` | `kalman_material` | Two components with kept fractions 0.95 and 0.7, as in a Bethe-Heitler mixture, both directions: each has the q/p, Jacobian row, q/p noise and energies of the component alone (bit for bit); its energy is z times that after the ionisation along the motion, the ionisation gain of E0 / z against it; the same scattering noise at the weighted mean midpoint; the reduction against the formulas; a stopping component dropped. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `mixture_capacity` | `kalman_material` | A mixture of `max_energy_loss_components` (6) components goes through the step and the reduction; a seventh component throws `std::length_error` from `add_component()`, for both mixtures, `std::bad_alloc` from the construction from a list. |
| [Material effects](propagation.md#material-effects) | `energy_loss_sign_cases` | `kalman_material` | `energy_loss_sign()`: +1 along the motion and -1 against it, for both directions of motion; equal planes count as a step towards larger z. |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `kept_fraction_component` | `kalman_material` | A kept fraction z = 0.9, var(z) = 0.01: E1 = z Ec along the motion, the inverse against it, the noise of z in both directions, the Jacobian against finite differences. |
| [Material effects](propagation.md#material-effects) | `implicit_midpoint_iterations` | `kalman_material` | Iterations of the implicit midpoint in 4 mm of graphite, both directions, each count checked through the maximum (no result with n - 1, the energy of 200 iterations bit for bit with n): 3 for a muon of 1 GeV/c, 4 at 300 MeV/c, 7 for a proton of 500 MeV/c, with the midpoint equation solved to the tolerance and the energy of the material step; slow convergence at the end of the range (proton of 100 MeV/c gaining energy: overshoot of the explicit start, contraction factor below 0.6 at the solution, 52 iterations); along the motion the proton stops (no result). |
| [Mixture of energy-loss components](propagation.md#mixture-of-energy-loss-components) | `material_step_mixture_checks_model` | `kalman_material` | Invalid models rejected with `std::invalid_argument`; a straight track leaves every component unchanged. |
| [Material effects](propagation.md#material-effects) | `fixed_budget_interval` | `material_types` | Interval of the layers and their order, along and against the motion (moved to the tests of the material component, `tests/standalone/material/`, with the same cases). |
| [Material effects](propagation.md#material-effects) | `separate_lookup_states` | `material_types` | Two probes of the same const budget have separate lookup states. The other tests of the material component are listed in its README. |
| [Material effects](propagation.md#material-effects) | `round_trip_with_layers_on_planes` | `kalman_material` | Forward and back with layers on both end planes, both directions: the initial state again, and a layer on the starting plane not crossed. |
| [Material effects](propagation.md#material-effects) | `energy_loss_direction` | `kalman_material` | Energy lost along the motion and gained against it, for both directions; charge sign kept. |
| [Material effects](propagation.md#material-effects) | `stopping_particle` | `kalman_material` | A slow muon stops in a thick layer: no result. |
| [Material effects](propagation.md#material-effects) | `empty_budget` | `kalman_material` | With no layer crossed, the result of the field-only `propagate()`, bit for bit. |
| [Material effects](propagation.md#material-effects) | `jacobian_vs_finite_differences` | `kalman_material` | F with field and material against finite differences, both directions, along and against the motion, for a muon and an alpha. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `distance_to_wire` | `kalman_filter` | Distance of closest approach d and position along the wire L. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `wire_geometry_from_the_ends` | `kalman_filter` | Length, direction and z of a `wire_geometry` from its two ends. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `wire_normal` | `kalman_filter` | The normal equal to the vector along the wire turned by +90 degrees, and to the row H of `wire_position`, exactly. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `side_of_the_wire` | `kalman_filter` | `wire_side()` on both sides of wires at several angles, with slopes, and for a track through the wire; with its side `wire_time()` gives the later of the two times. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `drift_model_linear_relation` | `kalman_filter` | Time, radius and slope of `drift_model` by hand, exact; time increasing with the radius; time and radius odd, slope even. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `drift_model_radius_inverts_time` | `kalman_filter` | `radius(time(r))` equal to r: exact for v_d = 1/16 mm/ns, within the two roundings for 0.05 mm/ns, on 1000 random radii. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `drift_model_slope_vs_finite_differences` | `kalman_filter` | `dtime_dradius()` against the central difference of `time()`, within the rounding of the difference. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `drift_radius_inverts_the_time_model` | `kalman_filter` | `drift_radius()` of the time predicted by `wire_time()` equal to side * d for either side, on 1000 random states, within the rounding of the times. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `crossing_time_contains_the_true_time` | `kalman_filter` | The true time inside the interval for random distances and positions along the wire; the two ends and the midpoint exact; a negative radius or length and a NaN TDC rejected. |
| [Measurement noise V](measurement_update.md#measurement-noise-v) | `time_variance_is_the_square_of_the_resolution` | `kalman_filter` | `reco_calibration::time_variance()` against the square by hand, exact. |
| [Measurement prediction h](measurement_update.md#measurement-prediction-h) | `wire_position_is_linear` | `kalman_filter` | The row H of `wire_position` independent of the state, and h(x + dx) = h(x) + H dx for large changes of the position and of the slopes. |
| [Projection matrix H](measurement_update.md#projection-matrix-h) | `time_derivatives` | `kalman_filter` | dt_{TDC}/dt = 1, dt_{TDC}/d(q/p) = 0, and the derivative across the wire equal to side / (rho v_d) up to the small term from L. |
| [Projection matrix H](measurement_update.md#projection-matrix-h) | `time_derivatives_vs_finite_differences` | `kalman_filter` | The whole row of the time model against Richardson-extrapolated central differences of the same model, on 2000 random states and wires (straight and stereo, both sides); relative tolerance 1e-6 plus the rounding bound of the differences, which only matters for derivatives close to zero. |
| [Gain K and update](measurement_update.md#gain-k-and-update) | `update_rejects_non_positive_weight` | `kalman_filter` | A weight that is zero, negative or NaN rejected; the default weight equal to 1; a small weight pulls less, a weight above 1 is accepted and pulls more; chi2 independent of the weight. |
| [Gain K and update](measurement_update.md#gain-k-and-update) | `symmetrize_takes_symmetric_part` | `kalman_filter` | `detail::symmetrize()` equal to (C + C^T) / 2 element by element, and an exactly symmetric matrix returned unchanged, bit for bit. |
| [Smoother](measurement_update.md#smoother) | `pulls_on_toy_tracks` | `kalman_filter` | Pulls of the fitted parameters on toy tracks: filtered on the last plane ([Gain K and update](measurement_update.md#gain-k-and-update)) and smoothed on the first ([Toy fits](#toy-fits)). |
| [Deterministic annealing filter](daf.md) | `weights` | `kalman_daf` | The weight formula at three temperatures; weight 1/2 at the cutoff; no 0 / 0 far above the cutoff; weights adding up to 1 without cutoff; a non-finite chi2 gets weight 0. |
| [Deterministic annealing filter](daf.md) | `known_sides_equal_plain_fit` | `kalman_daf` | With the true side only, T = {1} and no final pass, the DAF equals the plain filter and smoother, with both initial-weight options, in both directions; weights 1 and ndf = 30 - 6 without cutoff. |
| [Deterministic annealing filter](daf.md) | `left_right`, `backward_track` | `kalman_daf` | Left-right resolution, pulls on the first site and chi2/ndf on 250 toy tracks along +z and 200 along -z ([Deterministic annealing filter on toy tracks](#deterministic-annealing-filter-on-toy-tracks)). |
| [Deterministic annealing filter](daf.md) | `noise` | `kalman_daf` | Noise digits on 20% of the planes: mean weight of the noise below 0.05; left-right resolution and pulls ([Deterministic annealing filter on toy tracks](#deterministic-annealing-filter-on-toy-tracks)). |
| [Deterministic annealing filter](daf.md) | `final_pass_chi2` | `kalman_daf` | chi2/ndf with the final pass close to 1, above 1.1 without it, close to 1 with a diffuse seed; smoothed chi2 smaller. |
| [Deterministic annealing filter](daf.md) | `outlier` | `kalman_daf` | A TDC shifted by 20 sigma gets weight below 0.01 on both sides, and the 50 tracks are fitted. |
| [Deterministic annealing filter](daf.md) | `failures` | `kalman_daf` | Every `daf_status` with a reason, never an exception: invalid inputs and hypotheses, propagation failure, covariance not positive definite, a skipped site, no measurements; empty result after a failure. Invalid DAF settings and settings not set fail `check()`, naming the key; an infinite `chi2_cut` is valid. |
| [Deterministic annealing filter](daf.md) | `candidate_order` | `kalman_daf` | The order of the candidates in a site does not change the result. |
| [Deterministic annealing filter](daf.md) | `prior_off_the_first_site` | `kalman_daf` | A seed upstream of the first site gives the same weights and states. |
| [Deterministic annealing filter](daf.md), [Engine and session](usage.md#engine-and-session) | `session_fit_matches_free_function` | `kalman_daf` | `session.fit` identical to `daf_fit()` with a probe of the same field and the same settings, bit for bit; copies of the DAF settings in the session; other settings give another result; a second fit overwrites the result; an unbound session throws. |
| [Deterministic annealing filter](daf.md), [Engine and session](usage.md#engine-and-session) | `session_fit_with_own_material` | `kalman_daf` | `session.fit(track, seed)` with a material of its own identical, bit for bit, to `daf_fit()` with a probe of the same budget; without material, identical to `daf_fit()` with an empty `fixed_material_budget`; the two differ; an explicit probe replaces the material of the session; an unbound session throws. |
| [Deterministic annealing filter](daf.md), [Engine and session](usage.md#engine-and-session) | `hypothesis_from_track` | `kalman_daf` | One session fits the same proton track with `track.hypothesis` = proton and = muon: each fit identical, bit for bit, to `daf_fit()` with that hypothesis; the fits differ, the proton is earlier on the first site and later on the last, and the elapsed time differs by the difference of the times of flight from the fitted momenta, within 0.1% ([Deterministic annealing filter on toy tracks](#deterministic-annealing-filter-on-toy-tracks)). |
| [Fit direction](daf.md#fit-direction) | `stopping_proton_against_the_motion` | `kalman_daf` | 20 toy protons stopping in the layer after their last site (10 MeV there, about 85 MeV on the first site): along the motion, with the momentum 2% low, the first track fails with `propagation_failed` (18 of 20 do, always with that status); against the motion, from a seed on the last site with sigma(q/p) 10%, all succeed, the states are in the order given, sigma(q/p) / \|q/p\| falls across every layer and stays the same between layers (within 1e-6), the q/p pull on the first site is within 3, and the mean of dp/p within 3 statistical errors of 0 (+0.04%, width 0.27%). |
| [Fit direction](daf.md#fit-direction) | `both_directions_agree` | `kalman_daf` | 20 toy muons of 1 GeV/c fitted along and against the motion: on the first site the difference of the states is below 0.05 sigma with the true sides and weights 1 (largest 0.023), and below 0.2 sigma with the sides competing on the tracks whose weights agree within 0.1 (largest 0.078), at least 15 of 20 tracks (17). |
| [Process noise matrix Q](propagation.md#process-noise-matrix-q), [Fit direction](daf.md#fit-direction) | `traversed_radiation_lengths_of_the_fit` | `kalman_daf` | 5 toy muons of 1 GeV/c on their mean trajectory, in 0.6 T and without field, with extra graphite layers on the first site, on the last site and beyond it: `session.fit()` along and against the motion records `radiation_lengths()` of the material along the straight line of its seed from its site to the last site of the fit, bit for bit, equal to the sum of thickness x sqrt(1 + tx^2 + ty^2) / X0 at the slopes of the seed on the toy layers and the one on the last site (1e-14 relative); without field the two directions give the same T. |
| [Fit direction](daf.md#fit-direction) | `direction_and_order` | `kalman_daf` | For both directions of motion: the order of the motion along it and the reverse order against it accepted; the other combinations, a seed moving the other way, sites not monotonic and a value that is not a direction rejected as `invalid_input`, with a reason naming the sites and the rule. |
| [Fit direction](daf.md#fit-direction), [Engine and session](usage.md#engine-and-session) | `session_fit_direction` | `kalman_daf` | `session.fit` without the direction identical, bit for bit, to `daf_fit()` along the motion, for both overloads; with `against_motion` identical to `daf_fit()` against the motion; the direction recorded in the result; empty result after a failure. |
| [Engine and session](usage.md#engine-and-session) | `unbound`, `bound`, `move` | `kalman_session` | Unbound session (operations throw, no session from an unbound field or material probe), copies of the settings (DAF settings included), move leaving the source unbound; not copyable (`static_assert`). |
| [Engine and session](usage.md#engine-and-session), [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `propagate_with_own_material` | `kalman_session` | `session.propagate(state, z, hyp)` of a session with a material identical to `propagate()` with a probe of the same budget and the radiation lengths of that propagation (the material along the straight line of the state to z), forward, backward and against the motion; the material used; an explicit probe replaces it. |
| [Engine and session](usage.md#engine-and-session) | `move_with_material` | `kalman_session` | The material probe moves with the session: the source unbound, the target propagating through the material; assigning a session without material removes it (field-only propagation). |
| [Engine and session](usage.md#engine-and-session), [Seeds](usage.md#seeds) | `propagate_in_field_ignores_the_material` | `kalman_session` | `session.propagate_in_field()` of a session with and without a material identical, bit for bit, to the field-only `propagate()`, for a muon and for the massless hypothesis, forward and backward; `propagate()` of the session with a material refuses the massless hypothesis; an unbound session throws. |
| [Engine and session](usage.md#engine-and-session) | `propagate_matches_free_function` | `kalman_session` | `session.propagate` identical to `propagate()` with a probe of the same field and the same settings, in both directions; another field gives another result. |
| [Engine and session](usage.md#engine-and-session), [Process noise matrix Q](propagation.md#process-noise-matrix-q) | `session_propagate_with_material` | `kalman_material` | `session.propagate` with a material, given or held by the session, identical to `propagate()` with a probe of the same field, the same settings and the radiation lengths of that propagation, through all the layers, half of them and none; a propagation through half of the layers scatters with the radiation lengths of that half (smaller ty variance than with the whole, same q/p); the material and the step of the session used; an unbound session throws. |
| [Seeds](usage.md#seeds) | `exact_tdc_give_zero_chi2`, `known_shifts_give_their_chi2`, `the_distance_is_unsigned`, `seed_state_conversions`, `errors`, `failures_of_the_data_are_a_status`, `overload_with_the_geometry` | `seed_quality` | `seed_quality()` on a constructed track of nine wires in 0.6 T: exact TDC give chi2 = 0 exactly and ndf = 3; a TDC moved by 1 sigma gives 1, two by -2 and +3 sigma give 13, a drift distance moved by 1 mm gives (1 mm / v_d / sigma)^2, the time of the seed late by sigma gives 9 (within 1e-9); TDC written from the unsigned distance fit wires on both sides of the track (chi2 < 1e-9); `to_kalman_state()` and `set_seed_state()` map state and covariance through the named indices, bit for bit; 6 hits, hits that are not one per key in its order (one missing, one more, two swapped, one of another key), a hit twice, a state not finite and a bad direction refused, an unbound session throws; a state too steep for the propagator and a 1 MeV state that curls before the wires give the reason of a failed propagation, a TDC that is not finite that of a residual not finite naming the hit, with chi2 NaN and ndf 0, without throwing; the overload with the geometry, on the test geometry, gives the result of the other on the hits of `make_located_hit()` bit for bit, and refuses a key outside the store (`std::out_of_range`) and a channel of no wire. |
| [Configuration](usage.md#configuration) | `missing_keys` | `kalman_engine` | An error naming each missing key, the `"daf"` and `"material_model"` sections and each of their keys included. |
| [Configuration](usage.md#configuration) | `material_model_errors` | `kalman_engine` | An unknown `type` (also in another case, or not a string), another key inside `"material_model"`, a `"material_model"` that is not an object, a missing `type`: each rejected with its message. |
| [Engine and session](usage.md#engine-and-session) | `material_model_none`, `material_model_stations` | `kalman_engine` | `"none"`: the sessions propagate through the layers of the tracker as the field-only `propagate()`, bit for bit. `"stations"`: the sessions propagate as `propagate()` with a probe of a `station_material_budget` of the same tracker and table and the radiation lengths of that propagation, losing energy and adding scattering noise. |
| [Material models](propagation.md#material-models), [Engine and session](usage.md#engine-and-session) | `station_budget_layers` | `kalman_engine` | One layer of `station_material_budget` for each layer of `tracker_info`, sorted by z, with its centre, thickness and the properties of `sand::material_table` (every property, bit for bit); a 4 mm graphite target with X0 = 191.5 mm; no lookup state. |
| [Material models](propagation.md#material-models) | `station_budget_crossed_layers` | `kalman_engine` | The layers between two planes, forward and backward in order, with partly crossed layers at both ends (in if the centre is in the interval, out otherwise), ends on layer centres, nothing inside a gap, outside the tracker or for an empty interval, all of them across the tracker. |
| [Material models](propagation.md#material-models) | `station_budget_matches_fixed_budget` | `kalman_engine` | The binary search gives the layers of the linear scan of `fixed_material_budget` on the same layers, for 2000 random intervals in both directions. |
| [Material models](propagation.md#material-models) | `station_budget_errors` | `kalman_engine` | A material not in the table (named in the message), a layer without thickness and an X0 different from that of the table stop the construction. |
| [Deterministic annealing filter](daf.md), [Engine and session](usage.md#engine-and-session) | `fit_with_station_material` | `kalman_engine` | A 1 GeV/c muon simulated with a session of a `"stations"` engine through the first metre of the tracker, wire planes in three views at the gas layers, exact times, both sides: `session.fit(track, seed)` succeeds. |
| [Configuration](usage.md#configuration) | `configured_values` | `kalman_engine` | Configured values, the DAF settings included, and their copies in a session of the engine; the session propagates with the field of `sand::geoinfo` (three components, each of them used). |
| [Configuration](usage.md#configuration) | `missing_keys`, `invalid_configurations`, `wrong_type_and_out_of_range`, `field_key_rejected`, `daf_unknown_key` | `kalman_engine` | Rejection of invalid configurations with `std::invalid_argument`, invalid DAF values included: each missing key, value of the wrong type (integers not converted) and value out of range is named with its full path; a `"field"` key is unknown and the message points to the `"field_model"` key of `sand::geoinfo`; an unknown key in `"daf"` is rejected and named. |
| [Configuration](usage.md#configuration) | `geoinfo_without_field` | `kalman_engine_no_field` | Without a field in `sand::geoinfo` the engine is not built, and the message says how to configure it. |
| [Engine and session](usage.md#engine-and-session) | `042_kalman_engine` | `042_kalman_engine` | In a job: `make_session()` bound, settings of the engine in the session, the DAF settings included; propagation identical to `propagate()` with a probe of the same field; the helix of `helix_in_uniform_field` with the same numbers and tolerances; `max_step`, `max_slope` and `t0_offset` of the engine used; a simple fit with `session::fit()` (12 planes, both sides, exact times) succeeds, with the true side above 0.5 beyond 0.5 mm of drift and the q/p pull within 3; with `"none"` no material in the engine, and `fit(track, seed)` identical, bit for bit, to `fit()` with an empty `fixed_material_budget`. |
| [Relation to the helix parametrisation](conventions.md#relation-to-the-helix-parametrisation) | `helix_parametrisation` | `kalman_propagator` | State built from the helix parameters (both charge signs, positive, negative and zero dip, four values of phi_h, a unit charge and an alpha), propagated with the Runge-Kutta propagator to another point of the helix and compared with it: position within 10 nm, slopes within 1e-8; also \|v\|, the momentum and the inverse relations. |
| [Equivalent forms of the covariance update](measurement_update.md#equivalent-forms-of-the-covariance-update) | `covariance_forms_agree` | `kalman_filter` | The Joseph form computed by `update()`, the short form and the information form equal for the optimal gain, with and without a weight. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `digits/*` | `tracker_mc_truth` | The owner of a digit is the particle of its earliest signal, among equal times the lowest deposit; a digit with signals of two particles is shared, one with two signals of one particle is not; a NaN time never owns; a digit without signals has no owner; the digits of a particle ordered by the true time on the plane of the wire, NaN last; the time of the deposit interpolated at the z of the wire and clamped to its ends. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `trajectory/ends`, `trajectory/inelastic_end` | `tracker_mc_truth` | End at rest, inelastic end (process 4, subtype 121) and decay in flight told apart; the true \|p\| on the last chord of an inelastic end extrapolated with the slope of the previous chord (270 MeV/c, not the 140 of the interpolation towards 0), interpolated at an end at rest and at a decay in flight; the projection on the closest chord off the trajectory. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `trajectory/crossings`, `trajectory/backward_and_at_rest`, `trajectory/state_on_the_plane` | `tracker_mc_truth` | The state on a plane (position, slopes, \|p\|, q/p, time, direction) against the values written out; a plane on the boundary of two deposits crossed once; a particle moving towards smaller z; the deposit extended to the plane of a wire it does not reach; a deposit parallel to the plane or a particle at rest gives no state. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `trajectory/end_volumes` | `tracker_mc_truth` | `end_volume_kind()` on paths of the drift geometry of the samples: targets (C3H6 and C), drift cells (gas and wires), mylar, frames, modules and the tracker node itself inside the envelope; a straw and the target, view and frame of a generic station; outside it, the volume around the tracker, GRAIN, a sibling whose name starts with that of the tracker, and an empty tracker path; the full path of the tracker or its path relative to the root of the geometry, with or without a final `/`. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `trajectory/stop_in_a_target` | `tracker_mc_truth` | A proton ending at rest in a C target stops in the tracker; at rest outside the envelope it does not; ending in an inelastic interaction in the target it is in the tracker but does not stop. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `lookups/crossing_and_particle` | `tracker_mc_truth` | `crossing_at()`, `event_truth::find()`, and `stops_in_tracker()` from the end volume and the end at rest. |
| [Tracks from the truth](usage.md#tracks-from-the-truth) | `506_tracker_ideal_tracks` | `506_tracker_ideal_tracks` | On 4 events: one track per true charged particle with at least `min_hits` digits (11), each digit of a track owned by its particle and in the order of the motion, two hits (both sides) per digit, sites monotonic in z, `validate()` of every track; the e± tracks (2) not fitted with the reason of the module and no hypothesis summary; the others fitted or failed with the true \|PDG\| as hypothesis, against the motion exactly when the particle stops in the tracker; at least one track fitted and one fitted against the motion. |

`daf_toy_study` is not run by ctest: it is the manual study of the deterministic annealing filter on the
toy of `kalman_daf` ([Deterministic annealing filter on toy tracks](#deterministic-annealing-filter-on-toy-tracks)), built with the tests and run by hand.

`gun_propagation_check.cpp` is not run by ctest. It compares the propagator with edep-sim trajectories of a particle gun
([Propagator against the edep-sim truth](#propagator-against-the-edep-sim-truth)) and needs an edep-sim file; build it
against `sand_tracker_kalman_engine`, `sand_magnetic_field`, `sand_particle_table` and ufw (include paths
`src/data/tracker`, `src/data/common`, `include` and the Geant4 include directory for CLHEP), ROOT and the edep-sim I/O
library.

## Propagator against the edep-sim truth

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
material of the stations is in [With the material of the stations](#with-the-material-of-the-stations).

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

The time of flight agrees within 0.1 ps (rms) for all samples.

### Open: the dy bias

The mean dy is not zero within its statistical error for several samples: its sign follows the
charge and it decreases with the momentum roughly like the bending itself, about 0.5% of the bending over a step for
the muons (-6.3 μm against the +1280 μm of the field-off row at 1 GeV). This is the behaviour of a field slightly
lower on average than the uniform 0.6 T of the propagator along the selected points; energy loss, which the
field-only propagation ignores, would give the opposite sign. It is not yet understood and will be revisited with a
field map ([Known limits and planned extensions](propagation.md#known-limits-and-planned-extensions)).

### With the material of the stations

Validation of the `"stations"` material model ([Configuration](usage.md#configuration)) on the same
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
  These are the numbers of the mean energy loss alone. With its fluctuations in the noise the q/p pulls of the muons
  are 1.18-1.23 wide, those of the pions 1.18-1.29 and those of the protons of 500-750 MeV 1.17-1.22
  ([Energy-loss fluctuations in the fits](#energy-loss-fluctuations-in-the-fits)): the excess over 1 had mostly
  another origin, the Highland formula applied per thin layer
  ([Material scan and Highland per layer](#material-scan-and-highland-per-layer)). These are the numbers before issue
  185; with the logarithm on the radiation lengths traversed by the track see
  [Highland on the traversed radiation lengths](#highland-on-the-traversed-radiation-lengths).
- Low-energy protons (100 and 200 MeV) mostly fail with `"stations"` (about 30% of the fits succeed; 71% and 56%
  with the seed q/p smeared by 1%). The failures happen mostly in the first DAF pass (temperature 81, equal weights):
  the fitted momentum drifts far below the true one (at the layer where the fit stops, the fitted kinetic energy is a
  median 0.33 of the true one at 100 MeV and 0.18 at 200 MeV), and the energy-loss step then stops the particle, as it
  would stop a real proton of that energy. The energy-loss step itself is accurate
  ([Material effects](propagation.md#material-effects)): replacing it with a fine integration leaves the success rates
  unchanged within 1%. Fitted against the motion they succeed in 99.6-99.7% of the cases
  ([Fit direction](#fit-direction)).
- Cost, Debug build: 206 ms per fit of a 1 GeV muon with `"none"`, 332 ms with `"stations"` (x1.6), with 2.68 layers
  crossed on average per propagation step.

### Material scan and Highland per layer

Issue [178](https://baltig.infn.it/dune/sandreco/-/issues/178). Two systematic effects of the `"stations"` model: the
q/p pulls of the tracks that leave the tracker are 1.17-1.31 wide (slopes up to 1.17), and the stopping protons fitted
against the motion have a momentum bias of -1.16% (100 MeV) and -0.61% (200 MeV). The field is uniform in the simulation
and in the fit. A study compares the material of the geometry with that of the model along straight lines, and fits the
particle-gun samples with study versions of the material step and of the station budget: the switches are in a study
copy of the library, not in the library. The fix of the first effect, the logarithm of Highland on the radiation lengths
traversed by the track, is in the library since issue 185
([Highland on the traversed radiation lengths](#highland-on-the-traversed-radiation-lengths)); the numbers below are
those of the study.

**Material along straight lines.** Along each line, the volumes of the geometry
(`nd_hall_with_lar_tms_sand_drift1_v2026.03.06`), found by TGeo navigation, against the layers of
`station_material_budget` with the path length of the fit (thickness times sqrt(1 + tx² + ty²)). Both take the
properties of `sand::material_table` by the name of the material. For each line: the sum of x/X0, and the mean energy
loss of a 1 GeV muon and of a 200 MeV proton at fixed energy (`bethe_bloch()` times the path, a measure of the
material and not of the range), from the upstream face of the first station (z = 22867.94 mm) to the downstream face
of the last (z = 25790.00 mm). The tracker has 81 stations: a chamber of two planes without target (0.00038 X0), 8
graphite stations (0.02143 X0 each) and 72 C3H6 stations (0.01110 X0 each), in 9 supermodules. All stations extend
over |x| < 1610 mm; in y their half height around the axis of SAND (y = -2384.73 mm) is 631 to 1878 mm, depending on
the supermodule. The gun point is (0, -2384.73, 23910) mm.

| Line | Geometry in the tracker: X0, dE μ, dE p [MeV] | Model: X0, dE μ, dE p [MeV] | Wires X0 | Frames X0 | Model outside the extent X0 | Geometry beyond the tracker X0 |
|------|------|------|------|------|------|------|
| axis, along z | 0.972, 90.5, 196.3 | 0.971, 90.5, 196.2 | 0 | 0 | 0 | 0 |
| axis + 2.5 mm in y (a row of wires), along z | 1.201, 92.4, 199.7 | 0.971, 90.5, 196.2 | 0.230 | 0 | 0 | 0 |
| gun point, tx 0.3 | 1.027, 94.6, 205.1 | 1.014, 94.4, 204.8 | 0.012 | 0 | 0 | 0 |
| gun point, ty -0.3 | 1.074, 95.0, 205.8 | 1.014, 94.4, 204.8 | 0.059 | 0 | 0 | 0 |
| gun point, tx 0.5, ty 0.5 | 1.105, 97.6, 211.4 | 1.190, 110.8, 240.3 | 0.062 | 0 | 0.149 | 8.59 |
| axis + 650 mm in y, along z | 4.418, 237.0, 509.4 | 0.971, 90.5, 196.2 | 1.741 | 1.827 | 0.121 | 0 |
| axis + 1000 mm in y, along z | 0.851, 79.2, 171.8 | 0.971, 90.5, 196.2 | 0 | 0 | 0.121 | 11.75 |
| axis + 1700 mm in y, along z | 0.488, 45.4, 98.4 | 0.971, 90.5, 196.2 | 0 | 0 | 0.486 | 31.93 |
| x = 1600 mm, along z | 0.972, 90.5, 196.3 | 0.971, 90.5, 196.2 | 0 | 0 | 0 | 0 |
| x = 1650 mm, along z | 14.721, 1156.4, 2508.6 | 0.971, 90.5, 196.2 | 0 | 14.720 | 0.971 | 0 |
| average of 2000 lines near the gun axis | 1.287, 106.2, 230.0 | 0.988, 92.0, 199.5 | 0.126 | 0.204 | 0.031 | 0.47 |
| average of 4000 lines along z, whole tracker | 1.916, 154.2, 334.3 | 0.971, 90.5, 196.2 | 0.100 | 1.073 | 0.229 | 15.68 |

The lines near the gun axis start within 50 mm of it, with |tx| < 0.1 and |ty| < 0.3. The first column is the total
X0 crossed by each line in the tracker (issue [174](https://baltig.infn.it/dune/sandreco/-/issues/174)); a gun track
crosses 51 stations, 0.618 X0 in the model (0.70 with the wires on average).

Per station, inside the extent of the station (mean over the stations of each kind; the random lines count only where
they are inside the station):

| Line | Station | Geometry X0 | Model X0 | Geometry dE μ [MeV] | Model dE μ [MeV] | Geometry dE p [MeV] | Model dE p [MeV] |
|------|---------|-------------|----------|---------------------|------------------|---------------------|------------------|
| axis | graphite | 0.02143 | 0.02143 | 1.673 | 1.673 | 3.625 | 3.625 |
| axis | C3H6 | 0.01110 | 0.01110 | 1.070 | 1.070 | 2.322 | 2.322 |
| near the gun axis | graphite | 0.02337 | 0.02178 | 1.713 | 1.700 | 3.708 | 3.684 |
| near the gun axis | C3H6 | 0.01289 | 0.01128 | 1.101 | 1.087 | 2.383 | 2.359 |

By material, in the tracker, average of the lines near the gun axis (the model has slightly more target and Mylar
because about 10% of these lines leave the extent of the last supermodule, where the model keeps its layers):

| Material | Geometry X0 | Model X0 | Geometry dE μ [MeV] | Model dE μ [MeV] | Geometry dE p [MeV] | Model dE p [MeV] |
|----------|-------------|----------|---------------------|------------------|---------------------|------------------|
| targets | 0.9145 | 0.9434 | 86.64 | 89.40 | 188.16 | 194.16 |
| Mylar | 0.0221 | 0.0229 | 1.75 | 1.80 | 3.72 | 3.84 |
| gas | 0.0208 | 0.0214 | 0.77 | 0.79 | 1.46 | 1.51 |
| wires | 0.1257 | 0 | 1.03 | 0 | 1.90 | 0 |
| frames | 0.2037 | 0 | 16.01 | 0 | 34.72 | 0 |
| air | 0.0005 | 0 | 0.04 | 0 | 0.07 | 0 |

- Inside the stations and between the wires the model is the geometry: along the axis the two agree in every
  station to the last digit, 0.97131 X0 in total.
- The wires are missing. Each drift plane has gold field wires (radius 0.1 mm) and sense wires (radius 0.04 mm), one
  of each per cell of 20.28 mm: averaged over the plane, 1.797 μm of gold, 5.37e-4 X0, three planes per station, so
  0.0016 X0 per station. Near the gun axis they add 0.126 X0 to 0.988 (13%) but only 1.1% of the mean energy loss.
  The wires of all modules are aligned, so a straight line along z on a row of wires crosses one in every module
  (0.23-0.44 X0). A track meets few wires: on average 2.4 field and 1.0 sense wires over the whole tracker, 1.5 and
  0.6 for a gun track, discrete kicks rather than a uniform layer.
- Between the stations there is only the air (`Air35C`) of the 14.8 mm gaps between supermodules: 0.00033 X0 and
  0.025 MeV for a 1 GeV muon along the axis. Negligible.
- Outside the extent of the stations the geometry has the graphite frames of the supermodules, 80 mm wide and 350 mm
  deep (1.83 X0 along z), and beyond them the calorimeter; the model keeps its layers there. Among the gun samples,
  21-22% of the muons of 500 MeV cross a frame at the downstream end (median 23 mm of graphite, about 0.12 X0), none
  at 1 GeV or above. Their q/p pulls are as wide as at 1-2 GeV, and dropping the model layers outside the extent of
  each station changes the numbers of the fits on the first site by at most 1.3e-5 (a pull width): the frames and the
  layers outside the extent do not cause the wide pulls. Splitting the 500 MeV muons by whether they cross a frame
  does not isolate the frame: the selection is a consequence of the scattering, and the two classes have q/p pull
  means of -1.4 and +0.4.

**Energy loss against the truth.** For pairs of consecutive true points of the primary that do not end at rest, the
true loss of kinetic energy against the mean loss integrated with `bethe_bloch()` from the true energy at the first
point along the chord, through the volumes of the geometry and through the model layers, per station crossed, protons
of 200 MeV:

| Kinetic energy at the first point [MeV] | Stations | Truth [MeV] | Geometry | Geometry without wires | Model | Model with wires |
|-----------------------------------------|----------|-------------|----------|------------------------|-------|------------------|
| 25-50 | 257 | 13.62 | 13.53 | 13.33 | 13.18 | 13.34 |
| 50-100 | 5692 | 6.21 | 6.22 | 6.16 | 6.18 | 6.24 |
| 100-150 | 10327 | 3.80 | 3.81 | 3.77 | 3.77 | 3.81 |
| 150-200 | 14922 | 2.72 | 2.74 | 2.71 | 2.71 | 2.74 |

With the material of the geometry, the library's Bethe-Bloch agrees with the simulation within 1% from 25 to 200 MeV
(1.0010 of the truth for the muons of 1 GeV); without the wires, the model loses 0.3-0.8% less than the truth, 1.1%
less for the muons of 1 GeV. The large deficits of the model, up to a factor 2 below 25 MeV, appear only in the pairs
that end where the proton stops, where the chord is much shorter than the true path; the hint of issue 158 (20 MeV of
the model against 31 MeV of the truth per pair of planes) is not reproduced at any energy above 25 MeV. Integrated
backwards, from the true energy at the last point before the stop to the first point, the model gives a momentum on
the first point lower than the true one by 0.18% at 200 MeV and higher by 0.11% with the wires.

**Highland per layer.** The fit applies the Highland formula to each layer, with its own x/X0 in the logarithm
([Process noise matrix Q](propagation.md#process-noise-matrix-q)). For a 1 GeV muon along the axis, the quadratic sum
of the angles of the 645 layers is 10.09 mrad, that of the 81 stations (each taken whole) 10.20 mrad, and the formula
applied once to the 0.971 X0 of the line 12.23 mrad, 21% more. A station is almost only its target (0.0209 of 0.0214
X0 in graphite), so taking it whole changes little; the deficit comes from the logarithm of the thin layers.

**Fits.** The truth-assigned tracks of the particle-gun samples (module `tracker_ideal_tracks` with
`tracker_validation`, issues 180 and 181: `drift_fast_digi`, `min_hits` 10, seed 180), muons, pions and protons, 1000
events each, on the first site. The study versions of the library, without any switch, give every number of the
summaries bit for bit. Variants:

- per station: the logarithm of Highland on the x/X0 of the station of the layer, the variance of each layer
  proportional to its x/X0 (the angle of the station shared among its layers);
- total T: the logarithm on fixed total radiation lengths T (0.20, 0.35 or 0.62 X0, the last those of a gun track), the
  variance of each layer proportional to its x/X0;
- wires: a gold layer of 1.797 μm at the centre of each gas layer, with its energy loss and its scattering, or with its
  energy loss only. In gold (I = 790 eV) Bethe-Bloch is not positive for protons below about 0.36 MeV, close to the
  kinetic energy on the last site of the stopping protons (median 0.6-0.8 MeV): the first version stopped the
  backward fits there (79% and 84% success); in the versions below a wire layer loses no energy where Bethe-Bloch is
  not positive.

Along the motion, the core widths of the q/p and slope pulls, and the core mean and sigma of dp/p (ranges over the
samples of each group):

| Variant | Group | q/p | tx | ty | dp/p mean | dp/p sigma | chi2/ndf median |
|---------|-------|-----|----|----|-----------|------------|-----------------|
| library | μ⁺, μ⁻ 0.5-2 GeV | 1.19-1.24 | 1.03-1.13 | 0.98-1.05 | -0.10% to +0.14% | 3.14-3.39% | 0.91-0.95 |
| library | π⁺, π⁻ 0.5-2 GeV | 1.17-1.31 | 1.03-1.16 | 1.04-1.13 | -0.30% to +0.16% | 3.74-4.22% | 0.93-0.97 |
| library | p 500, 750 MeV | 1.16-1.25 | 1.08-1.10 | 1.01-1.07 | -0.02% to +0.02% | 4.36-4.60% | 0.94-0.96 |
| per station | μ⁺, μ⁻ 0.5-2 GeV | 1.18-1.22 | 1.03-1.12 | 0.97-1.05 | -0.10% to +0.14% | 3.14-3.39% | 0.90-0.95 |
| per station | π⁺, π⁻ 0.5-2 GeV | 1.16-1.30 | 1.02-1.15 | 1.03-1.12 | -0.31% to +0.16% | 3.74-4.22% | 0.92-0.96 |
| per station | p 500, 750 MeV | 1.15-1.24 | 1.07-1.09 | 1.00-1.07 | -0.02% to +0.03% | 4.36-4.61% | 0.94-0.96 |
| total 0.20 | μ⁺, μ⁻ 0.5-2 GeV | 1.05-1.09 | 0.94-1.03 | 0.90-0.96 | -0.10% to +0.14% | 3.17-3.39% | 0.87-0.93 |
| total 0.20 | π⁺, π⁻ 0.5-2 GeV | 1.06-1.18 | 0.94-1.05 | 0.96-1.04 | -0.30% to +0.16% | 3.74-4.24% | 0.89-0.95 |
| total 0.20 | p 500, 750 MeV | 1.04-1.11 | 0.98-1.00 | 0.94-0.99 | -0.00% to +0.04% | 4.41-4.60% | 0.91-0.94 |
| total 0.35 | μ⁺, μ⁻ 0.5-2 GeV | 1.03-1.07 | 0.92-1.01 | 0.88-0.95 | -0.10% to +0.14% | 3.17-3.39% | 0.86-0.93 |
| total 0.35 | π⁺, π⁻ 0.5-2 GeV | 1.05-1.15 | 0.91-1.03 | 0.94-1.03 | -0.30% to +0.15% | 3.72-4.24% | 0.89-0.95 |
| total 0.35 | p 500, 750 MeV | 1.02-1.10 | 0.96-0.98 | 0.93-0.98 | -0.00% to +0.01% | 4.42-4.64% | 0.91-0.93 |
| total 0.62 | μ⁺, μ⁻ 0.5-2 GeV | 1.01-1.05 | 0.91-1.00 | 0.87-0.94 | -0.10% to +0.14% | 3.17-3.39% | 0.86-0.93 |
| total 0.62 | π⁺, π⁻ 0.5-2 GeV | 1.03-1.13 | 0.89-1.04 | 0.93-1.00 | -0.30% to +0.15% | 3.72-4.24% | 0.89-0.94 |
| total 0.62 | p 500, 750 MeV | 1.00-1.08 | 0.95-0.96 | 0.91-0.96 | +0.01% to +0.03% | 4.44-4.63% | 0.90-0.93 |
| wires | μ⁺, μ⁻ 0.5-2 GeV | 1.14-1.18 | 1.00-1.09 | 0.94-1.02 | -0.08% to +0.16% | 3.14-3.39% | 0.89-0.94 |
| wires | π⁺, π⁻ 0.5-2 GeV | 1.12-1.26 | 0.98-1.12 | 1.01-1.09 | -0.27% to +0.18% | 3.74-4.23% | 0.91-0.96 |
| wires | p 500, 750 MeV | 1.11-1.20 | 1.04-1.06 | 0.98-1.03 | +0.06% to +0.07% | 4.40-4.59% | 0.93-0.95 |
| wires, energy loss only | μ⁺, μ⁻ 0.5-2 GeV | 1.19-1.24 | 1.04-1.13 | 0.98-1.05 | -0.08% to +0.16% | 3.14-3.39% | 0.91-0.95 |
| wires, energy loss only | π⁺, π⁻ 0.5-2 GeV | 1.17-1.31 | 1.03-1.17 | 1.04-1.13 | -0.26% to +0.17% | 3.74-4.22% | 0.92-0.97 |
| wires, energy loss only | p 500, 750 MeV | 1.16-1.25 | 1.08-1.09 | 1.01-1.08 | +0.03% to +0.04% | 4.36-4.61% | 0.94-0.96 |
| wires + total 0.62 | μ⁺, μ⁻ 0.5-2 GeV | 0.95-0.99 | 0.87-0.95 | 0.83-0.90 | -0.08% to +0.17% | 3.18-3.39% | 0.84-0.92 |
| wires + total 0.62 | π⁺, π⁻ 0.5-2 GeV | 0.96-1.06 | 0.86-0.99 | 0.87-0.96 | -0.28% to +0.16% | 3.74-4.26% | 0.87-0.94 |
| wires + total 0.62 | p 500, 750 MeV | 0.95-1.04 | 0.91 | 0.87-0.92 | +0.05% | 4.45-4.66% | 0.89-0.92 |
| wires, energy loss only, + total 0.62 | μ⁺, μ⁻ 0.5-2 GeV | 1.01-1.05 | 0.91-1.00 | 0.87-0.94 | -0.08% to +0.16% | 3.17-3.39% | 0.86-0.93 |
| wires, energy loss only, + total 0.62 | π⁺, π⁻ 0.5-2 GeV | 1.03-1.13 | 0.89-1.03 | 0.93-1.00 | -0.27% to +0.16% | 3.72-4.24% | 0.89-0.94 |
| wires, energy loss only, + total 0.62 | p 500, 750 MeV | 1.00-1.10 | 0.95-0.96 | 0.91-0.96 | +0.05% to +0.06% | 4.44-4.63% | 0.90-0.93 |

Against the motion, the protons that stop (success, core mean and sigma of dp/p, median, half width 16-84% and
fraction beyond 3 of the q/p pull):

| Variant | Sample | Success | dp/p mean | dp/p sigma | q/p pull: median, half width, beyond 3 |
|---------|--------|---------|-----------|------------|----------------------------------------|
| library | p 100 MeV | 99.6% | -1.16% | 0.16% | +2.96, 1.06, 47% |
| library | p 200 MeV | 99.2% | -0.61% | 0.50% | +1.68, 1.46, 20% |
| total 0.62 | p 100 MeV | 99.6% | -1.16% | 0.15% | +2.91, 1.09, 45% |
| total 0.62 | p 200 MeV | 99.2% | -0.61% | 0.49% | +1.68, 1.44, 20% |
| wires | p 100 MeV | 99.1% | -0.89% | 0.15% | +2.11, 0.90, 9% |
| wires | p 200 MeV | 98.3% | -0.32% | 0.50% | +0.84, 1.39, 8% |
| wires, energy loss only | p 100 MeV | 99.6% | -0.88% | 0.18% | +2.19, 0.89, 9% |
| wires, energy loss only | p 200 MeV | 99.2% | -0.30% | 0.50% | +0.80, 1.41, 8% |
| wires, energy loss only, + total 0.62 | p 100 MeV | 99.6% | -0.88% | 0.17% | +2.13, 0.88, 8% |
| wires, energy loss only, + total 0.62 | p 200 MeV | 99.1% | -0.31% | 0.49% | +0.82, 1.37, 8% |

- The width of the q/p pulls comes from the Highland formula applied per layer. With the logarithm on the radiation
  lengths of the track (0.62 X0) the q/p pulls of the muons are 1.01-1.05, those of the protons of 500-750 MeV 1.00-1.08
  and of the pions 1.03-1.13 (1.09-1.13 for the π± of 1 GeV and the π⁻ of 2 GeV, probably the hadronic kinks of
  [Fit direction](#fit-direction)); bias and resolution do not change, chi2/ndf decreases by 0.02-0.05. The dependence
  on T is weak: 1.05-1.09 for the muons with T = 0.20.
- The slope pulls do not follow: they are 0.98-1.16 with the formula per layer and 0.87-1.04 with the logarithm on the
  track. The q/p error of the fit collects the scattering of the whole track, where the tails of the single thin
  layers add up to a wider core, as the formula for the whole material describes; the slopes on the first site
  depend on the few stations near it. One Gaussian noise per layer cannot match both: with the logarithm on the
  track, the slope errors are up to 15% too large.
- Taking each station whole (the angle of the station shared among its layers) changes the widths by 0.01-0.03: the
  station is its target.
- The wires make the energy loss of the model complete: the backward bias goes from -1.16% to -0.88% at 100 MeV and
  from -0.61% to -0.30% at 200 MeV, the fraction of q/p pulls beyond 3 from 47% and 20% to 8-9%. As scatterers
  (averaged over the plane) they narrow the q/p pulls by 0.05 and, with the logarithm on the track, make those of the
  muons 0.95-0.99: the two wires that a gun track meets on average are rare large kicks, not a uniform layer. They
  also lower the backward success to 99.1% and 98.3%.
- The rest of the backward bias, -0.9% at 100 MeV and -0.3% at 200 MeV, does not come from the material or from the
  mean energy loss (within 1% of the simulation from 25 MeV, and the backward integration of the complete material
  ends within 0.1% at 200 MeV): its origin is in the fit near the stopping point, below 25 MeV, or in its digits
  (40-58% of the digits of these protons are shared with their δ electrons).

Some pulls have nonzero means on the first site: with the library, ty -0.25 to -0.48 for the positive particles and
+0.34 to +0.49 for the negative ones, t +0.14 to +0.29, tx and q/p within ±0.09; with the logarithm on the track and
the wires, ty -0.23 to -0.42 and +0.31 to +0.43. The sign of ty follows the charge, as the bias of dy in the
propagator check ([Open: the dy bias](#open-the-dy-bias)); not studied here.

The library now takes the logarithm on the radiation lengths traversed by the track
([Highland on the traversed radiation lengths](#highland-on-the-traversed-radiation-lengths)); the rows "library" above
are the formula per layer that it replaced.

### Highland on the traversed radiation lengths

Issue [185](https://baltig.infn.it/dune/sandreco/-/issues/185). The fit takes the logarithm of the Highland formula on
the radiation lengths T traversed by the track, approximated by `sand::material_budget::radiation_lengths()` of the
material along the straight line of the seed from the first to the last site, computed once per fit
([Process noise matrix Q](propagation.md#process-noise-matrix-q)). The same jobs as in
[Material scan and Highland per layer](#material-scan-and-highland-per-layer) (28 particle-gun samples, 1000 events
each, `tracker_ideal_tracks` with `tracker_validation`, seed 180, uniform 0.6 T field, `"stations"`), run with the
library before the change ("per layer"), with the change ("track T") and with the study variant of issue 178 that fixes
T = 0.62 for every track ("fixed 0.62").

Along the motion, on the first site, ranges over the samples of each group (core widths of the pulls; q/p beyond 3:
fraction of the q/p pulls beyond 3):

| Version | Group | Success | q/p | tx | ty | x | y | q/p beyond 3 | dp/p mean | dp/p sigma | chi2/ndf median |
|---------|-------|---------|-----|----|----|---|---|--------------|-----------|------------|-----------------|
| per layer | μ⁺, μ⁻ 0.5-2 GeV | 100% | 1.19-1.24 | 1.03-1.13 | 0.98-1.05 | 0.99-1.07 | 0.98-1.05 | 2.0-2.9% | -0.10% to +0.14% | 3.14-3.39% | 0.91-0.95 |
| track T | μ⁺, μ⁻ 0.5-2 GeV | 100% | 1.01-1.05 | 0.91-1.00 | 0.87-0.94 | 0.93-1.01 | 0.93-0.98 | 0.8-1.7% | -0.10% to +0.14% | 3.17-3.39% | 0.86-0.93 |
| fixed 0.62 | μ⁺, μ⁻ 0.5-2 GeV | 100% | 1.01-1.05 | 0.91-1.00 | 0.87-0.94 | 0.93-1.01 | 0.93-0.98 | 0.7-1.7% | -0.10% to +0.14% | 3.17-3.39% | 0.86-0.93 |
| per layer | π⁺, π⁻ 0.5-2 GeV | 99.5-100% | 1.17-1.31 | 1.03-1.16 | 1.04-1.13 | 1.00-1.12 | 1.00-1.10 | 7.6-11.4% | -0.30% to +0.16% | 3.74-4.22% | 0.93-0.97 |
| track T | π⁺, π⁻ 0.5-2 GeV | 99.5-100% | 1.03-1.13 | 0.90-1.04 | 0.93-1.01 | 0.96-1.08 | 0.95-1.05 | 5.9-10.0% | -0.30% to +0.16% | 3.74-4.24% | 0.89-0.94 |
| fixed 0.62 | π⁺, π⁻ 0.5-2 GeV | 99.5-100% | 1.03-1.13 | 0.89-1.04 | 0.93-1.00 | 0.96-1.09 | 0.95-1.04 | 5.9-10.0% | -0.30% to +0.15% | 3.72-4.24% | 0.89-0.94 |
| per layer | p 500, 750 MeV | 99.0-99.4% | 1.16-1.25 | 1.08-1.10 | 1.01-1.07 | 1.05-1.09 | 1.04-1.06 | 7.2-8.9% | -0.02% to +0.02% | 4.36-4.60% | 0.94-0.96 |
| track T | p 500, 750 MeV | 99.0-99.4% | 1.01-1.11 | 0.95-0.96 | 0.92-0.96 | 1.00-1.03 | 0.99-1.01 | 6.4-7.7% | +0.01% to +0.03% | 4.44-4.63% | 0.90-0.93 |
| fixed 0.62 | p 500, 750 MeV | 99.0-99.4% | 1.00-1.08 | 0.95-0.96 | 0.91-0.96 | 1.00-1.03 | 0.99-1.01 | 6.4-7.6% | +0.01% to +0.03% | 4.44-4.63% | 0.90-0.93 |

The q/p pulls of the protons are 1.01 at 500 MeV and 1.11 at 750 MeV (1.16 and 1.25 per layer; 1.00 and 1.08 with T
fixed at 0.62).

Against the motion, the protons that stop (success, core mean and sigma of dp/p, median, half width 16-84% and
fraction beyond 3 of the q/p pull, core widths of the slope pulls, chi2/ndf median):

| Version | Sample | Success | dp/p mean | dp/p sigma | q/p pull: median, half width, beyond 3 | tx | ty | chi2/ndf |
|---------|--------|---------|-----------|------------|----------------------------------------|----|----|----------|
| per layer | p 100 MeV | 99.6% | -1.16% | 0.16% | +2.96, 1.06, 47% | 1.09 | 1.02 | 0.96 |
| track T | p 100 MeV | 99.6% | -1.16% | 0.16% | +2.93, 1.08, 45% | 1.00 | 0.94 | 0.91 |
| fixed 0.62 | p 100 MeV | 99.6% | -1.16% | 0.15% | +2.91, 1.09, 45% | 0.99 | 0.93 | 0.90 |
| per layer | p 200 MeV | 99.2% | -0.61% | 0.50% | +1.68, 1.46, 20% | 1.06 | 0.99 | 0.95 |
| track T | p 200 MeV | 99.2% | -0.61% | 0.49% | +1.68, 1.44, 20% | 0.94 | 0.88 | 0.87 |
| fixed 0.62 | p 200 MeV | 99.2% | -0.61% | 0.49% | +1.68, 1.44, 20% | 0.95 | 0.88 | 0.87 |

**Traversed radiation lengths.** T of the fits of the primary that succeed, quantiles 5%, 16%, 50%, 84%, 95% [X0]:

| Sample | Direction | T: 5%, 16%, median, 84%, 95% | Sites (median) |
|--------|-----------|------------------------------|----------------|
| μ± 500 MeV | along | 0.607, 0.618, 0.618, 0.618, 0.618 | 154 |
| μ± 1-2 GeV | along | 0.618, 0.618, 0.618, 0.618, 0.618 | 153-154 |
| π± 0.5-2 GeV | along | 0.111-0.133, 0.30-0.38, 0.618, 0.618, 0.618 | 152-153 |
| p 500, 750 MeV | along | 0.122-0.154, 0.37-0.40, 0.618, 0.618, 0.618 | 153 |
| p 100 MeV | against | 0.160, 0.168, 0.172, 0.176, 0.184 | 38 |
| p 200 MeV | against | 0.618, 0.645, 0.685, 0.741, 0.828 | 128 |

Over all the 19621 fits of a primary, the median is 0.618 X0. The tracks that cross the whole tracker have T = 0.618:
the slopes of the seed are small, and the straight line crosses the same layers. 22-29% of the fits of the pions and of
the protons of 500-750 MeV have T below 0.55, down to 0.1: their primary ends inside the tracker (it interacts or, for
the pions, decays). The stopping protons fitted against the motion have their seed on the last site, where they are
slow and scattered: the straight line at those slopes is longer than the track at 200 MeV.

**Straight line against the trajectory.** A first version of the change computed T along the seed trajectory, with the
field and the energy loss. On the same fits the straight line gives T within -7% and +4% of it (5% and 95% quantiles,
median -0.8%; -6% for the muons of 500 MeV, which the field bends most; +22% for the protons of 200 MeV against the
motion). T enters only through 0.038 ln T, so theta0 changes by -0.4% to +0.9% (1% and 99% quantiles). Bias,
resolution, success rate and chi2/ndf do not change; the pull widths along the motion change by at most 0.008 in any
sample of at least 100 fits. Against the motion the core width of the q/p pull of the protons of 100 MeV goes from
1.05 to 1.10 (median and half width 16-84% unchanged), and the slope pulls change by less than 0.01.

**Against the fixed T of issue 178.** For the tracks with T above 0.55 the two versions agree within 0.01 in every
pull. They differ on the short tracks, where the track T is smaller than 0.62 and so is the noise. q/p, tx and ty pull
widths (RMS of the pulls within ±4) by class of T:

| Sample | T class | Tracks | Per layer | Track T | Fixed 0.62 |
|--------|---------|--------|-----------|---------|------------|
| p 750 MeV | below 0.3 | 122 | 1.16, 1.08, 1.11 | 1.05, 1.02, 1.03 | 1.01, 1.01, 1.00 |
| p 750 MeV | 0.3-0.55 | 100 | 1.26, 1.06, 1.18 | 1.08, 1.03, 1.08 | 1.06, 1.02, 1.07 |
| p 750 MeV | above 0.55 | 743 | 1.32, 1.16, 1.07 | 1.17, 1.01, 1.02 | 1.17, 1.01, 1.02 |
| p 500 MeV | below 0.3 | 116 | 1.22, 1.11, 1.06 | 1.14, 1.05, 1.04 | 1.10, 1.03, 1.01 |
| p 500 MeV | above 0.55 | 758 | 1.22, 1.12, 1.11 | 1.11, 0.97, 1.01 | 1.10, 0.98, 1.01 |
| π⁺ 1 GeV | below 0.3 | 163 | 1.26, 1.14, 1.00 | 1.15, 1.11, 0.97 | 1.11, 1.09, 0.95 |
| π⁺ 1 GeV | above 0.55 | 690 | 1.33, 1.20, 1.20 | 1.15, 1.07, 1.09 | 1.14, 1.07, 1.09 |

- The q/p pulls of the muons are 1.01-1.05 wide, as with T fixed: the muons cross the whole tracker, and their T is
  0.61-0.62. Bias, resolution and success rates do not change; the chi2/ndf median decreases by 0.02-0.05.
- The pions and the protons of 500-750 MeV gain as much as with T fixed on the tracks that cross the tracker. On the
  short tracks the noise is the one Highland gives for their radiation lengths, 0.02-0.04 narrower in the pulls than
  with T fixed at 0.62, and their pulls stay 1.05-1.15 wide with either T: the end of these tracks is not modelled. This
  is why the q/p pulls of the protons of 750 MeV are 1.11 wide (1.08 with T fixed).
- The slope pulls on the first site are 0.87-1.00 for the muons and 0.92-0.96 for the protons of 500-750 MeV: their
  errors are up to 15% too large, the safe side for a vertex fit
  ([Process noise matrix Q](propagation.md#process-noise-matrix-q)). The x and y pulls narrow too, by 0.02-0.07.
- The stopping protons fitted against the motion (T 0.17 at 100 MeV, 0.69 at 200 MeV) keep their bias, resolution and
  q/p pulls; their slope pulls go from 1.02-1.09 to 0.88-1.00. The backward bias comes from the energy loss
  ([Material scan and Highland per layer](#material-scan-and-highland-per-layer)), not from the scattering.
- Every pass of a fit uses the same T. Without field the fits along and against the motion compute the same T for the
  same layers (the layers crossed depend only on the direction of motion); in a field their seeds have different
  slopes, and T differs by a few percent (test `traversed_radiation_lengths_of_the_fit`).

### Fit direction

Issue [169](https://baltig.infn.it/dune/sandreco/-/issues/169). Studies with a copy of `daf_fit()` that gives the
result of the library bit for bit, on the particle-gun samples above, `"stations"` model, about 1000 events per
sample. The fit along the motion has its seed on the first site, the fit against the motion on the last; both seeds
are the true state smeared by (1 mm, 0.01, 10% of q/p, 2 ns), with the same deviates. The two fits are compared on the
first site along the motion: the smoothed state along the motion, the filtered (and smoothed) state against it. The
numbers are those of the library before issue 185, with the Highland formula per layer; this study was not repeated
after it. The fits of the stopping protons against the motion with the current library are in
[Highland on the traversed radiation lengths](#highland-on-the-traversed-radiation-lengths).

**Why the stopping protons fail along the motion.** The protons of 100 and 200 MeV stop inside the tracker: on the
last site the true kinetic energy is below 2 MeV for 91% and 79% of the tracks (median 0.6-0.8 MeV). Along the
motion the energy loss amplifies the q/p error of the seed from layer to layer, and its sigma grows with it; when the
momentum is slightly low, the fit stops in a layer before the last site. The sign of the seed error decides: with the
seed q/p smeared by 1%, at 100 MeV, 54% of the fits fail when the seed momentum is low, 3% when it is high. The fits
that succeed are those that end with too much energy: their momentum on the first site is biased by +6.6% (100 MeV)
and +2.5% (200 MeV). The initial weights from the prediction and a first pass linearised on the propagated seed
raise the success rate only to 43-81%.

**Along and against the motion, on the first site.** Success, momentum bias and resolution (core mean and sigma of
dp/p), and the core width of the q/p pull:

| Sample | Success, along / against | dp/p mean | dp/p sigma | q/p pull width |
|--------|--------------------------|-----------|------------|----------------|
| μ⁺, μ⁻ 0.5-2 GeV | 100% / 100% | -0.11% to +0.18%, both | 3.1-3.4%, both | 1.18-1.23, both |
| π⁺, π⁻ 0.5-2 GeV | 98.7-100% / 98.7-100% | -0.42% to +0.18%, both | 3.8-4.1%, both | 1.18-1.29, both |
| p 500 MeV | 98.6% / 100% | -0.10% / -0.07% | 4.32% / 4.31% | 1.18 / 1.17 |
| p 750 MeV | 99.3% / 100% | -0.00% / -0.05% | 4.88% / 4.76% | 1.22 / 1.19 |
| p 100 MeV | 30.2% / 99.6% | +6.62% / -0.80% | 11.5% / 0.16% | 1.18 / 0.48 |
| p 200 MeV | 28.9% / 99.7% | +2.50% / -0.49% | 8.1% / 0.52% | 1.37 / 1.45 |

With the energy-loss fluctuations in the noise (issue [170](https://baltig.infn.it/dune/sandreco/-/issues/170)); the
numbers without them are in [Energy-loss fluctuations in the fits](#energy-loss-fluctuations-in-the-fits).

For the tracks that leave the tracker the pull widths of x, y, tx, ty and t, chi2/ndf and the fraction of sites with
the larger weight on the true side agree within statistics. The difference of the two first-site states, divided by
the sigma of the fit along the motion, has a core width below 0.02 for every parameter and sample: as for a linear
problem, the two directions give the same result, up to the linearisation.

**Hadronic kinks.** The differences have tails: in 0.1-1.4% of the muons and 6-11% of the pions and protons of 500-750
MeV they exceed 1 sigma. They are the tracks with a kink, a hadronic scattering that the fit does not model: with a
largest true change of direction between two sites above 50 mrad, 63-85% of the tracks differ by more than 1 sigma,
below 20 mrad at most 1.1%. In 80-95% of those the fit along the motion is closer to the truth, wherever the kink is. The
tails grow in the bending view; the momentum tails do not change:

| Sample | \|pull y\| > 3, along / against | \|dp/p\| > 15%, along / against |
|--------|-------------------------------|------------------------------|
| μ 0.5-2 GeV | 0.4-0.8% / 0.4-1.2% | 0.1-0.4% / 0.1-0.4% |
| π⁻ 500 MeV | 2.8% / 7.2% | 7.3% / 7.6% |
| π⁻ 2 GeV | 4.4% / 7.6% | 8.3% / 8.1% |
| p 500 MeV | 3.5% / 4.9% | 8.3% / 8.3% |

**Cost.** The same in the two directions: 222 and 224 ms per fit for μ⁻ 1 GeV, 206 and 206 ms for protons of 500 MeV
(Debug build, one job alone).

**Rule for the caller.** The rules below were applied to the two fits of each event. Each entry gives the success
rate, the core mean and sigma of dp/p, and the fraction of fits with \|pull y\| > 3:

| Rule | p 100 MeV | p 200 MeV | π⁻ 500 MeV |
|------|-----------|-----------|------------|
| along the motion | 30.2%, +6.6% / 11.5%, 1.3% | 28.9%, +2.5% / 8.1%, 3.2% | 99.0%, -0.10% / 3.85%, 2.8% |
| against the motion | 99.6%, -0.8% / 0.16%, 7.2% | 99.7%, -0.5% / 0.52%, 3.2% | 99.1%, -0.07% / 3.91%, 7.3% |
| against only if along fails | 99.6%, -0.9% / 0.75%, 6.2% | 99.7%, -0.4% / 0.76%, 3.0% | 99.1%, -0.10% / 3.85%, 2.9% |
| against if along fails or the track stops | 99.6%, -0.8% / 0.16%, 7.2% | 99.7%, -0.5% / 0.51%, 2.8% | 99.1%, -0.10% / 3.85%, 2.9% |

For the muons the last two rules give the fit along the motion. The last rule is the recommended one
([Engine and session](usage.md#engine-and-session)); in the study "the track stops" was the true kinetic energy on the
last site below 20 MeV, and the test on reconstructed quantities is still to be validated. The length of the track is
not a criterion: 24-31% of the pions and of the protons of 500-750 MeV end inside the tracker in an inelastic
interaction, and those are the tracks with the kinks.

**Open points.**

- The q/p pulls of the stopping protons fitted against the motion were 5-10 wide without the energy-loss
  fluctuations; with them (issue [170](https://baltig.infn.it/dune/sandreco/-/issues/170)) the core widths are 0.48
  at 100 MeV and 1.45 at 200 MeV, with 10% and 12% of the pulls beyond 3: the errors are now too large at 100 MeV and
  the distribution has tails ([Energy-loss fluctuations in the fits](#energy-loss-fluctuations-in-the-fits)).
- Against the motion the momentum of the stopping protons is biased by -0.5% to -0.8%. The energy-loss fluctuations
  do not change it (the mean loss is the same): -0.80% and -0.49% with and without them. The wires of the drift
  planes, missing from the `"stations"` model, explain about 0.3 points of it; the rest is not explained yet
  ([Material scan and Highland per layer](#material-scan-and-highland-per-layer)).
- In the study the seed on the last site is the true state there, smeared; a real seed needs the stopping point and
  an end momentum within about 10-50% (with 50% the success rate is 89-95%).

### Energy-loss fluctuations in the fits

Issue [170](https://baltig.infn.it/dune/sandreco/-/issues/170). The study of [Fit direction](#fit-direction), same
samples, seeds and random deviates, repeated with four models of the variance of the energy loss
([Energy-loss fluctuations](propagation.md#energy-loss-fluctuations)): none (the code before issue 170; its results
are identical, event by event, to those of the previous library), Bohr (the model of the library), the Gaussian with
the width of the Landau distribution, and the smaller of the two. The mean energy loss is the same in all four. On the
first site along the motion: the core width of the q/p pull, the fraction of q/p pulls beyond 3, and the core mean and
sigma of dp/p. The success rates are the same within 0.1% in every model. As in [Fit direction](#fit-direction), the
numbers are those of the library before issue 185 (Highland per layer).

Along the motion (seed on the first site):

| Sample | q/p pull width: none / Bohr / Landau / min | \|pull\| > 3: none / Bohr / Landau / min | dp/p mean: none / Bohr | dp/p sigma: none / Bohr |
|--------|------|------|------|------|
| μ⁺ 500 MeV | 1.22 / 1.19 / 1.22 / 1.22 | 2.6% / 2.6% / 2.6% / 2.6% | +0.02% / +0.03% | 3.08% / 3.09% |
| μ⁺ 1000 MeV | 1.22 / 1.19 / 1.22 / 1.22 | 2.9% / 2.8% / 2.9% / 2.9% | -0.05% / -0.05% | 3.20% / 3.19% |
| μ⁺ 1500 MeV | 1.23 / 1.21 / 1.23 / 1.23 | 3.4% / 3.0% / 3.4% / 3.4% | +0.02% / +0.03% | 3.34% / 3.34% |
| μ⁺ 2000 MeV | 1.24 / 1.21 / 1.24 / 1.24 | 3.4% / 3.2% / 3.4% / 3.4% | -0.10% / -0.10% | 3.40% / 3.40% |
| μ⁻ 500 MeV | 1.26 / 1.22 / 1.26 / 1.26 | 2.2% / 1.9% / 2.2% / 2.2% | +0.09% / +0.10% | 3.20% / 3.19% |
| μ⁻ 1000 MeV | 1.24 / 1.21 / 1.24 / 1.24 | 3.5% / 3.1% / 3.5% / 3.5% | -0.01% / -0.01% | 3.30% / 3.30% |
| μ⁻ 1500 MeV | 1.24 / 1.22 / 1.24 / 1.24 | 2.3% / 2.2% / 2.3% / 2.3% | +0.16% / +0.15% | 3.38% / 3.36% |
| μ⁻ 2000 MeV | 1.21 / 1.19 / 1.21 / 1.21 | 2.8% / 2.5% / 2.8% / 2.8% | +0.14% / +0.14% | 3.34% / 3.34% |
| π⁺ 500 MeV | 1.27 / 1.25 / 1.27 / 1.27 | 9.3% / 9.3% / 9.3% / 9.3% | -0.17% / -0.15% | 3.89% / 3.91% |
| π⁺ 1000 MeV | 1.29 / 1.28 / 1.29 / 1.29 | 7.8% / 7.7% / 7.8% / 7.8% | -0.05% / -0.04% | 3.94% / 3.94% |
| π⁺ 1500 MeV | 1.22 / 1.22 / 1.22 / 1.22 | 11.2% / 11.1% / 11.2% / 11.2% | -0.16% / -0.13% | 4.11% / 4.07% |
| π⁺ 2000 MeV | 1.24 / 1.23 / 1.24 / 1.24 | 8.0% / 7.6% / 8.0% / 8.0% | +0.18% / +0.18% | 3.81% / 3.81% |
| π⁻ 500 MeV | 1.25 / 1.23 / 1.25 / 1.25 | 10.0% / 9.9% / 10.0% / 10.0% | -0.11% / -0.10% | 3.86% / 3.85% |
| π⁻ 1000 MeV | 1.27 / 1.26 / 1.27 / 1.27 | 9.4% / 9.2% / 9.4% / 9.4% | -0.37% / -0.38% | 3.88% / 3.87% |
| π⁻ 1500 MeV | 1.25 / 1.24 / 1.25 / 1.25 | 7.7% / 7.4% / 7.7% / 7.7% | -0.09% / -0.09% | 3.79% / 3.79% |
| π⁻ 2000 MeV | 1.27 / 1.25 / 1.27 / 1.27 | 8.5% / 8.3% / 8.5% / 8.5% | -0.09% / -0.07% | 3.99% / 3.97% |
| p 100 MeV | 1.17 / 1.18 / 1.18 / 1.18 | 11.1% / 10.4% / 10.4% / 10.4% | +6.62% / +6.62% | 11.54% / 11.55% |
| p 200 MeV | 1.37 / 1.37 / 1.37 / 1.37 | 12.1% / 12.1% / 12.1% / 12.1% | +2.50% / +2.50% | 8.11% / 8.11% |
| p 500 MeV | 1.18 / 1.18 / 1.18 / 1.18 | 7.6% / 7.6% / 7.6% / 7.6% | -0.10% / -0.10% | 4.32% / 4.32% |
| p 750 MeV | 1.22 / 1.22 / 1.22 / 1.22 | 8.9% / 8.9% / 8.9% / 8.9% | -0.00% / -0.00% | 4.88% / 4.88% |

Against the motion (seed on the last site), protons; for the muons and pions the q/p pull widths are 1.21-1.26 and
1.19-1.30 without fluctuations, 1.18-1.23 and 1.18-1.29 with Bohr, unchanged with Landau and with the minimum:

| Sample | q/p pull width: none / Bohr / Landau / min | \|pull\| > 3: none / Bohr / Landau / min | dp/p mean: none / Bohr | dp/p sigma: none / Bohr |
|--------|------|------|------|------|
| p 100 MeV | 5.48 / 0.48 / 0.20 / 0.49 | 85.3% / 9.8% / 3.0% / 9.9% | -0.80% / -0.80% | 0.16% / 0.16% |
| p 200 MeV | 10.31 / 1.45 / 0.87 / 1.47 | 66.4% / 12.3% / 5.3% / 13.2% | -0.49% / -0.49% | 0.52% / 0.52% |
| p 500 MeV | 1.17 / 1.17 / 1.17 / 1.17 | 9.3% / 9.3% / 9.3% / 9.3% | -0.10% / -0.07% | 4.35% / 4.31% |
| p 750 MeV | 1.19 / 1.19 / 1.19 / 1.19 | 9.7% / 9.8% / 9.8% / 9.8% | -0.05% / -0.05% | 4.76% / 4.76% |

- Bohr narrows the q/p pulls of the muons by 0.02-0.04 and of the pions by up to 0.02, and the fraction beyond 3 by
  up to 0.6 percentage points; the momentum bias and resolution change by at most 0.04 percentage points.
- The Landau width (sigma about 70 keV per layer for muons and pions) changes nothing for muons and pions. For the
  stopping protons it is too large: pull widths 0.20 and 0.87 against the motion, and along the motion the bias of the
  protons of 100 MeV goes from +6.62% to +6.83% (sigma 11.8%) and against the motion from -0.80% to -0.74%.
- The minimum is the Landau width for muons and pions and the Bohr variance for the slow protons: the results of none
  for muons and pions, of Bohr for the protons.
- Against the motion the q/p pulls of the stopping protons go from 5.5 and 10.3 to 0.48 and 1.45 with Bohr. The
  distribution is not Gaussian: at 100 MeV a narrow core and 10% of the pulls beyond 3.
- The momentum bias of the stopping protons fitted against the motion, -0.80% and -0.49%, does not change.
- Along the motion the protons of 100 and 200 MeV still fail in 70% of the fits, as without fluctuations: the
  failures come from the mean energy loss, which is unchanged (and so is the fraction, 7% at 200 MeV, of true
  protons that the mean loss stops before their last site: it uses only the mean).

**Toy fits.** `daf_toy_study` ([Deterministic annealing filter on toy tracks](#deterministic-annealing-filter-on-toy-tracks)),
whose toy simulates the mean energy loss without fluctuations, so that the fit now adds a q/p noise that the toy does
not have: the q/p pull of the 1000 forward tracks has core width 1.019 (1.029 without the noise), the other pulls and
chi2/ndf change by less than 0.002, and the tables of that section change within their statistical errors. The fits
that end with a smoothed covariance that is not positive definite are 4 without the noise and 3 with it, on different
tracks of the diffuse seeds.

## Fits of truth-assigned tracks

Issue [180](https://baltig.infn.it/dune/sandreco/-/issues/180). The module `sand::tracker::tracker_ideal_tracks`
([Tracks from the truth](usage.md#tracks-from-the-truth)) in a full job on the 28 particle-gun samples: digitization
by `sand::drift::drift_fast_digi` (drift velocity 0.05 mm/ns, wire velocity 200 mm/ns, TDC resolution 3.5 ns,
integration time 100 ns, dead time 50 ns), `tracker_hit_builder`, then the module with `min_hits` 10 and its defaults
(seed smearing 1 mm, 0.01, 10% of \|q/p\| and 2 ns; the true \|PDG\| as hypothesis; direction from the truth). The
field is uniform, 0.6 T along x, the material model `"stations"`, the engine configured as in the studies of
[Fit direction](#fit-direction) and [Energy-loss fluctuations in the fits](#energy-loss-fluctuations-in-the-fits), with
which the fits are compared: on the first site along the motion, the success rate, the core mean and sigma of dp/p and
the core widths of the pulls (mean and rms iterated within 3 rms, as in those studies).

The numbers come from the module `sand::tracker::tracker_validation` run after `tracker_ideal_tracks` in the same job
(issue [181](https://baltig.infn.it/dune/sandreco/-/issues/181); definitions in
[Tracker: validation against the Monte Carlo truth](../tracker/validation.md)): the groups `primary/along` and
`primary/against` of its JSON summaries, one per sample, tabulated with `tools/validation_summary.py table` (options
`--group primary/along`, `--group primary/against`, and `--fields qop` for the q/p pull). A first version of these
numbers came from an external study script; the module reproduces it exactly: for each of the 53497 tracks of the 28
samples the status, direction, sites, hits, true momentum, dp/p, the six pulls, chi2, ndf and the fraction of correct
sides are the same, and so are all the numbers of the tables below. The only difference of definition is the chi2/ndf
median: the script took the upper median of the sorted values, the module interpolates between the two middle ones
(as `numpy.median`); it changes the third decimal for 5 samples (for example 1.004 and 1.000 for the protons of 100 MeV
fitted along the motion), not the two decimals printed here.

Only the primary particle of each event is compared. All the 28000 events are processed: `drift_fast_digi` no
longer stops on any of them (issue [182](https://baltig.infn.it/dune/sandreco/-/issues/182); 8 events have a few
deposits outside the drift modules, skipped with a warning). In the electron and positron samples every electron and
positron track (2243-3231 tracks per sample) is stored not fitted, with the reason of the module.

**Along the motion**: the primaries that do not stop in the tracker. Each entry is module / study; the pull widths are
those of x, y, tx, ty, q/p and t:

| Sample | Fits | Success | dp/p mean | dp/p sigma | Pull widths | chi2/ndf median |
|--------|------|---------|-----------|------------|-------------|-----------------|
| μ⁺, μ⁻ 0.5-2 GeV | 1000 | 100% / 100% | -0.10% to +0.14% / -0.10% to +0.15% | 3.14-3.39% / 3.09-3.40% | 0.96-1.13, q/p 1.19-1.24 / 0.97-1.12, q/p 1.19-1.22 | 0.91-0.95 / 0.84-0.91 |
| π⁺, π⁻ 0.5-2 GeV | 965-986 | 99.5-100% / 98.8-100% | -0.30% to +0.16% / -0.38% to +0.18% | 3.74-4.22% / 3.79-4.07% | 0.98-1.16, q/p 1.17-1.31 / 0.97-1.18, q/p 1.22-1.28 | 0.93-0.97 / 0.86-0.93 |
| p 500 MeV | 981 | 99.0% / 98.6% | -0.02% / -0.10% | 4.36% / 4.32% | 1.03-1.08, q/p 1.16 / 1.03-1.07, q/p 1.18 | 0.94 / 0.88 |
| p 750 MeV | 971 | 99.4% / 99.3% | +0.02% / -0.00% | 4.60% / 4.88% | 1.00-1.10, q/p 1.25 / 1.03-1.08, q/p 1.22 | 0.96 / 0.90 |

**Against the motion**: the primaries that stop in the tracker, the protons of 100 and 200 MeV (901 and 754 of them;
the module fits 9 protons of 500 MeV and 2 of 750 MeV against the motion as well):

| Sample | Success | dp/p mean | dp/p sigma | q/p pull: median, half width 16-84%, beyond 3 | chi2/ndf median |
|--------|---------|-----------|------------|-----------------------------------------------|-----------------|
| p 100 MeV | 99.6% / 99.6% | -1.16% / -0.80% | 0.16% / 0.16% | +2.96, 1.06, 47% / +2.09, 0.66, 10% | 0.96 / 0.70 |
| p 200 MeV | 99.2% / 99.7% | -0.61% / -0.49% | 0.50% / 0.52% | +1.68, 1.46, 20% / +1.07, 1.56, 12% | 0.95 / 0.78 |

The pulls of x, y, tx, ty and t are 0.99-1.17 wide against 0.95-1.06 in the study. The q/p pull is given by its
quantiles: its distribution is offset by the momentum bias, and its core width (1.02 / 0.48 at 100 MeV, 1.39 / 1.45 at
200 MeV) depends on where the iteration settles.

**Where the protons end.** A particle stops in the tracker if it ends at rest (zero momentum, not in an inelastic
interaction) with its last point anywhere inside the tracker envelope, `SANDtracker_PV_0` with every volume in it
(`particle_truth::end`, `end_volume_kind()`). All the primary protons of the two samples (1000 each; this needs no
digitization, so no event is lost) by the volume of their last point:

| Volume of the last point | p 100 MeV: at rest / inelastic | p 200 MeV: at rest / inelastic |
|--------------------------|--------------------------------|--------------------------------|
| drift cell (gas or wire) | 3 / 2 | 11 / 7 |
| straw | 0 / 0 | 0 / 0 |
| target (C3H6 or C) | 890 / 94 | 729 / 230 |
| other in the envelope (mylar) | 10 / 1 | 16 / 6 |
| outside the envelope | 0 / 0 | 0 / 1 |

The stopping protons are 903 and 756, almost all in a target (in C3H6: 884 and 720 of them). The rule before, the
last point among the last points in a DRIFT or STT volume of the edep-sim reader, gives the same answer for all 2000
protons: the reader assigns a volume to DRIFT by its name, and every volume under `SANDtracker_PV_0` (targets, mylar,
frames, the air of chambers and modules) has a name of its DRIFT list. The fits above are therefore unchanged.

The other protons of 100 and 200 MeV (80 and 216) do not stop: most end in an inelastic interaction. Fitted along the
motion, 88% and 81% succeed. They are not the population of the study, which fitted every proton along the motion (30%
and 29% succeed), so their numbers are not compared.

**Differences.** The module and the study differ in the input of the fit:

- the digits: the module fits those of `drift_fast_digi`. A wire plane can give several digits, of neighbouring
  wires, with a dead time, and 11-14% of the digits of the muons and pions are shared with another particle (58% and
  40% for the protons of 100 and 200 MeV, whose δ electrons stay in the cell). The study made one digit per plane, on
  the wire closest to the true crossing, with the TDC from the `wire_time` model of the fit;
- the sites: the module keeps the planes with a digit of the particle and cuts the track where it turns back in z. The
  study kept every plane crossed and stopped at a gap over 300 mm;
- chi2/ndf: the module stores the chi2 of the filter, the study used that of the smoother, which is smaller;
- the random deviates of the seed are different.

Along the motion the success rates, momentum bias and resolution, and pull widths agree within statistics: the
digitization of `drift_fast_digi` and the assignment from the truth add no visible effect. Against the motion the
momentum resolution and the errors of the fit are the same (the median sigma(p)/p on the first site is 0.39% / 0.38%
at 100 MeV, 0.34% / 0.34% at 200 MeV; this number and the bias for the tracks with many shared digits below are from
the study of issue 180, the module does not compute them). The momentum bias is larger: -1.16% against -0.80% at 100 MeV, about one sigma
of the fit, and it gives the offset of the q/p pulls. It does not depend on the fraction of shared digits (-1.16% for
the tracks with more than 60% of them), and the time pulls are centred (median +0.09 at 100 MeV, +0.05 at 200 MeV).
Its origin is open, as is that of the bias of the study ([Fit direction](#fit-direction)).

**Reproducibility.** The job is reproducible bit for bit with a fixed seed: two runs of the 28 samples with the same
configuration give identical outputs. `drift_fast_digi` orders the wires by DAQ channel, so the order of the digits and
the deviates of the TDC smearing do not depend on memory addresses (issue
[182](https://baltig.infn.it/dune/sandreco/-/issues/182)), and the module draws six deviates per track, in the order
of the tracks. Before that fix the order of the digits followed the addresses of the wires and changed from run to run;
the numbers above replace those of that version, from which they differ within statistics.

## Toy fits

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

## Deterministic annealing filter on toy tracks

**Toy.** The toy of `kalman_daf`. Detector: 30 wire planes 50 mm apart, 10 mm pitch, a 4 mm graphite layer every
three planes, 0.6 T along x. Calibration: `time_resolution` = 3.5 ns, `drift_velocity` = 0.05 mm/ns,
`wire_velocity` = 200 mm/ns, no offset; `max_step` = 50 mm. The wires are oriented as in `sand::geoinfo::drift_info`:
in the 0 degree view (X) they run along x and measure y, the bending coordinate; the U and V views are rotated by -5
and +5 degrees; the readout end is at smaller x. Tracks: 1 GeV/c muons generated with the library, with random
scattering at each layer. On each plane the closest wire, with its TDC time smeared by the resolution; the drift
distance is at most half the pitch, 5 mm. Seed: the true state on the first site smeared with, and carrying, a
diagonal covariance; unless stated, sigma(x, y) = 1 mm, sigma(tx, ty) = 0.01, sigma(q/p) = 10%, sigma(t) = 2 ns. DAF
settings `standard_daf()` ([Deterministic annealing filter](daf.md), final pass included), both sides of each wire as candidates.

All the numbers come from the current code. Since issue 185 the scattering of the toy tracks uses, like the fit, the
Highland formula with the logarithm on the radiation lengths traversed by the track, so the tracks and the numbers
differ from the earlier ones by statistical amounts. The samples of 200-250 tracks are those of `kalman_daf`, which
prints them with `--log_level=message`. The larger samples (1000 tracks, the seed table and the variants) come from the
manual study `daf_toy_study` (`tests/standalone/kalman/daf_toy_study.cpp`), with the same toy (`kalman_daf_toy.hpp`) and
its own random seeds; it is built with the tests and run by hand:

```
build/tests/standalone/kalman/daf_toy_study --log_level=message
```

It takes about 9 minutes in a Debug build. With 500 tracks the statistical error of an efficiency of 97-99% in one
drift bin is 0.2-0.4%.

**ctest samples.** 250 forward, 200 backward and 250 noise tracks. Fraction of sites where the true side gets weight
above 0.5, by drift distance:

| Drift [mm] | 0-0.1 | 0.1-0.25 | 0.25-0.5 | 0.5-1 | 1-2   | 2-3   | 3-5   |
|------------|-------|----------|----------|-------|-------|-------|-------|
| forward    | 58%   | 78%      | 97%      | 98.4% | 99.7% | 99.7% | 99.5% |
| backward   | 57%   | 78%      | 96%      | 99.7% | 99.9% | 99.9% | 99.5% |
| 20% noise  | 47%   | 72%      | 93%      | 97.4% | 97.4% | 97.7% | 98.1% |

Pulls of the smoothed parameters on the first site. The core width is the RMS of the pulls within ±4; the statistical
error of the means is about 0.065.

|                      | x     | y     | tx    | ty    | q/p   | t    |
|----------------------|-------|-------|-------|-------|-------|------|
| forward: mean        | -0.01 | 0.08  | 0.03  | -0.10 | 0.05  | 0.22 |
| forward: core width  | 0.93  | 1.00  | 0.99  | 1.02  | 0.95  | 0.96 |
| forward: RMS         | 0.93  | 1.12  | 0.99  | 1.02  | 0.95  | 0.96 |
| backward: mean       | 0.04  | 0.00  | 0.05  | 0.01  | -0.14 | 0.16 |
| backward: core width | 0.90  | 1.02  | 0.99  | 0.99  | 1.03  | 1.02 |
| backward: RMS        | 0.90  | 1.02  | 0.99  | 1.02  | 1.03  | 1.02 |
| noise: mean          | 0.00  | -0.01 | -0.06 | -0.02 | -0.01 | 0.32 |
| noise: core width    | 0.98  | 1.12  | 0.95  | 1.07  | 1.07  | 1.04 |
| noise: RMS           | 0.98  | 1.42  | 1.09  | 1.16  | 1.12  | 1.04 |

- Time on the first site, fitted minus true: +0.16 ns (forward), +0.12 ns (backward), +0.25 ns (noise), for an RMS of
  0.75-0.82 ns.
- chi2/ndf: mean 0.91 (forward), 0.92 (backward), 0.98 (noise); with the smoothed residuals 0.78-0.82. Sites close to
  the wire, where the two sides share the weight, count as one measurement in ndf and contribute little to chi2.
- Noise (another wire one or two cells away, random TDC time in the drift window, on 20% of the planes): mean weight
  of the noise candidates 0.0006.
- Passes: 9.7-10.4 on average, final pass included. 97.6% (forward), 97% (backward) and 92.8% (noise) of the fits
  converge within the 10 extra passes.
- A TDC time shifted by 20 sigma gets weight below 1e-66 on both sides in 50 tracks out of 50, and the tracks are
  fitted.
- With the true sides given and weights 1 (`final_pass_chi2`, 60 tracks): chi2/ndf 0.96 with the final pass, 1.23
  without it, 0.96 with a seed that is diffuse to begin with; 0.79 with the smoothed residuals.

**1000 forward tracks.** Efficiency 98.7%, 99.4%, 99.5% and 99.5% in the bins 0.5-1, 1-2, 2-3 and 3-5 mm. Pull means
within ±0.04, except the time (+0.20); core widths 0.98-1.06; beyond 5: 0.8% of the y pulls, 0.4% of the ty pulls,
none for the others. Time on the first site +0.15 ns (RMS 0.77 ns). chi2/ndf 0.93, 0.79 with the smoothed residuals.
10.2 passes on average, 95.3% converged. With the true sides given and weights 1 (1000 tracks): chi2/ndf 1.00 with the
final pass, 1.25 without it, 1.00 with a diffuse seed; 0.82 with the smoothed residuals.

**Station material.** The same 1000 forward tracks (same random seed) simulated and fitted with the material of the
tracker stations instead of the toy graphite layers: a `station_material_budget` of the drift geometry, shifted along
z so that the 30 planes see the first 1.5 m of the tracker (318 layers instead of 9). No failure; pull means within
±0.03 except the time (+0.18); core widths 0.95-1.05, beyond 5: 0.5% of the y pulls; chi2/ndf 0.94, 0.73 with the
smoothed residuals; 10.6 passes, 93.8% converged; true side above 0.5 in 97.0% of the sites (97.6% with the toy
layers).

**Seed.** 500 forward tracks per line, `standard_daf()`. Fraction of sites where the true side gets weight above 0.5,
by drift distance, with the mean of the time pull on the first site and the RMS of the q/p pull. sigma(q/p) is 25% of
q/p in the lines with 0.05 on the slopes, 10% in the others.

| sigma(x, y) | sigma(tx, ty) | sigma(t) | 0.5-1 mm | 1-2 mm | 2-3 mm | 3-5 mm | t pull mean | q/p pull RMS |
|-------------|---------------|----------|----------|--------|--------|--------|-------------|--------------|
| 10 mm       | 0.05          | 20 ns    | 76.3%    | 77.9%  | 83.2%  | 84.2%  | 5.95        | 1.32         |
| 5 mm        | 0.05          | 10 ns    | 95.1%    | 96.8%  | 97.8%  | 97.6%  | 0.78        | 1.08         |
| 1 mm        | 0.01          | 10 ns    | 96.8%    | 97.4%  | 98.0%  | 98.4%  | 0.46        | 1.02         |
| 2 mm        | 0.02          | 5 ns     | 98.7%    | 99.2%  | 99.3%  | 99.2%  | 0.22        | 0.93         |
| 5 mm        | 0.05          | 2 ns     | 98.7%    | 99.6%  | 99.5%  | 99.4%  | 0.24        | 1.04         |
| 2 mm        | 0.02          | 2 ns     | 99.2%    | 99.5%  | 99.6%  | 99.6%  | 0.21        | 1.03         |
| 1 mm        | 0.01          | 2 ns     | 99.3%    | 99.4%  | 99.7%  | 99.5%  | 0.12        | 0.99         |
| 0.5 mm      | 0.005         | 1 ns     | 99.3%    | 99.6%  | 99.6%  | 99.7%  | 0.15        | 1.02         |

**Variants.** 500 forward tracks per line; for each seed the variants use the same tracks. Same efficiency as above.

| Seed           | Settings                              | 0.5-1 mm | 1-2 mm | 2-3 mm | 3-5 mm | Failed fits |
|----------------|---------------------------------------|----------|--------|--------|--------|-------------|
| 5 mm, 10 ns    | `standard_daf()`                      | 96.4%    | 97.5%  | 98.0%  | 98.5%  | 0           |
| 5 mm, 10 ns    | no variance annealing                 | 71.7%    | 71.5%  | 78.7%  | 81.4%  | 3           |
| 5 mm, 10 ns    | `prediction` initial weights          | 96.6%    | 97.3%  | 97.7%  | 98.0%  | 0           |
| 5 mm, 10 ns    | one pass at 81: {81, 9, 4, 1, 1}      | 65.5%    | 71.4%  | 79.5%  | 81.5%  | 0           |
| 1 mm, 2 ns     | `standard_daf()`                      | 99.1%    | 99.6%  | 99.3%  | 99.6%  | 0           |
| 1 mm, 2 ns     | no variance annealing                 | 99.5%    | 99.2%  | 99.4%  | 99.6%  | 0           |
| 1 mm, 2 ns     | `prediction` initial weights          | 97.6%    | 97.5%  | 97.6%  | 97.1%  | 0           |
| 1 mm, 2 ns     | one pass at 81: {81, 9, 4, 1, 1}      | 96.7%    | 98.0%  | 98.6%  | 98.3%  | 0           |
| 1 mm, 2 ns     | true side only (one candidate a site) | 99.8%    | 99.9%  | 99.8%  | 99.8%  | 0           |

The failed fits end with a smoothed covariance that is not positive definite, after 9-17 passes; three of the 500 fits
of the seed table with sigma(x, y) = 10 mm fail in the same way. With the true side
given, 99.81% of all the sites have weight above 0.5.

**Particle hypothesis** (`hypothesis_from_track`). One 1 GeV/c proton track, fitted by the same session with the
proton and the muon hypothesis: the time on the first site is 0.91 ns earlier with the proton, the time on the last
site 0.86 ns later. The elapsed time from the first to the last site differs by 1.7665 ns between the two fits,
against 1.7665 ns from the fitted momenta and 1/beta of the two masses, and 1.79 ns at the true momentum of the
start. Over 40 such tracks, chi2/ndf is 1.05 with the proton hypothesis and 1.26 with the muon one (printed by the
test, not checked).
