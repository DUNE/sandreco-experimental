# Kalman filter library for the tracker

<!-- Links to a section use the id that GitLab generates from the heading: [text](page.md#slug). For Doxygen,
docs/doxygen_kalman_filter.py adds the same ids to the headings and rewrites these links; it rejects two headings with
the same id in one page. In the Doxygen HTML a link text in code font (backticks) is shown in normal font. -->

The core of the Kalman library, `src/data/tracker/kalman_engine/kalman/` in the target `sand_tracker_kalman_engine` of
the global `sand::tracker::kalman::engine` ([Usage](usage.md)), contains the math of the track fit for the SAND tracker:
the track state, its propagation through the magnetic field and the material, the measurement models for a single wire,
the Kalman update, the smoother and the deterministic annealing filter, which fits a track whose measurements compete
(the two sides of a wire, other digits on the same plane). Nothing in it is specific to one tracker technology: the
measurement model applies to drift chambers and straw tubes alike, and is the same model used by the fast digitizations
`drift_fast_digi` and `stt_fast_digi`. The tracks of the chain are fitted by `sand::tracker::track_fitter` ([Track
fit](../tracker/pattern_recognition.md#track-fit)), which uses the propagation, the update and the smoother of these
pages with its own annealing; `daf_fit()` is used by the track finder only. These pages describe what the library
computes, with which formulas, and where in the code; they assume that the reader knows what a track fit is, but not
this code. The Doxygen documentation of each function points to its page and section here.

## Pages

- [Conventions](conventions.md): units, frame and field, notation and symbols, the state vector and its covariance,
  the relation to the helix parametrisation of other SAND track fits.
- [The filter in brief](kalman_in_brief.md): the four steps of the Kalman filter (propagation, measurement
  prediction, update, smoothing) and the code that implements each of them.
- [Propagation and material](propagation.md): the propagator in the magnetic field and its Jacobian, multiple
  scattering and energy loss in thin layers, the material models, the known limits.
- [Measurement model and update](measurement_update.md): the drift-time and coordinate models of a wire, their
  derivatives, the measurement variance, the update, the smoother and the forms of the covariance update.
- [Deterministic annealing filter](daf.md): the fit of a track with competing measurements and left-right
  ambiguity, the annealing schedule, the result and the outcomes.
- [Using the library](usage.md): the target and its three parts, the engine and the fit, the configuration keys, how
  a module fits a track, the truth of the digits, the public interface.
- [Tests and validation](validation.md): every test, the comparison with the edep-sim truth of the particle-gun
  samples, the toy fits and the toy studies of the deterministic annealing filter.

The validation of the tracks against the Monte Carlo truth (module `track_validation`: association, efficiency,
clones, fakes, the fit at the start of the track, electrons) is described in
[Tracker: validation against the Monte Carlo truth](../tracker/validation.md).

## Reading paths

- Using the library in a module: [Using the library](usage.md), then [Conventions](conventions.md) for the units and
  the state vector.
- Understanding the fit: [The filter in brief](kalman_in_brief.md), [Propagation and material](propagation.md),
  [Measurement model and update](measurement_update.md), [Deterministic annealing filter](daf.md), with
  [Notation](conventions.md#notation) for the symbols.
- Checking the results: [Tests and validation](validation.md), then the known limits in
  [Propagation and material](propagation.md#known-limits-and-planned-extensions) and
  [Deterministic annealing filter](daf.md#approximations-and-known-limitations).

## Diagrams

Two Mermaid flowcharts, rendered by GitLab only and not part of the Doxygen documentation:

- [Job flow](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_job.md): what a job configures and
  builds before a module fits a track: the geometry, `sand::geoinfo` with the field and `tracker_info`,
  `sand::material_table`, the material, the calibration of the wires, `sand::tracker::tracker_kalman` with the step, the
  engine with the settings, the fit of each track.
- [Fit flow](https://baltig.infn.it/dune/sandreco/-/blob/main/docs/kalman/diagram_fit.md): what `daf_fit()` does
  with one track: the checks, the initial weights, one filter and smoother per temperature, the passes at
  T = 1 until the weights converge, the final pass and the `daf_status` of the outcome.

## References

1. Wikipedia, "Kalman filter", https://en.wikipedia.org/wiki/Kalman_filter, including the Rauch-Tung-Striebel
   smoother (cited in [The filter in brief](kalman_in_brief.md),
   [Gain K and update](measurement_update.md#gain-k-and-update) and [Smoother](measurement_update.md#smoother)).
2. R. Fruhwirth, "Application of Kalman filtering to track and vertex fitting", Nucl. Instrum. Meth. A 262 (1987)
   444 (cited in [The filter in brief](kalman_in_brief.md) and
   [Gain K and update](measurement_update.md#gain-k-and-update)).
3. Wikipedia, "Runge-Kutta methods", https://en.wikipedia.org/wiki/Runge%E2%80%93Kutta_methods (cited in
   [Propagator f](propagation.md#propagator-f)).
4. Particle Data Group, S. Navas et al., "Review of Particle Physics", Phys. Rev. D 110 (2024) 030001, chapter
   "Passage of particles through matter", https://pdg.lbl.gov (cited in
   [Process noise matrix Q](propagation.md#process-noise-matrix-q) and
   [Material effects](propagation.md#material-effects), for the Highland formula and the Bethe-Bloch formula, and in
   [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations), for the fluctuations of the energy loss).
5. R. Fruhwirth and A. Strandlie, "Track fitting with ambiguities and noise: a study of elastic tracking and
   nonlinear filters", Comput. Phys. Commun. 120 (1999) 197 (cited in [Deterministic annealing filter](daf.md)).
6. R. M. Sternheimer, M. J. Berger and S. M. Seltzer, "Density effect for the ionization loss of charged particles in
   various substances", Atomic Data and Nuclear Data Tables 30 (1984) 261 (cited in
   [Material effects](propagation.md#material-effects)).
7. Particle Data Group, "Atomic and nuclear properties of materials", https://pdg.lbl.gov/AtomicNuclearProperties
   (cited in [Material effects](propagation.md#material-effects), for the properties and the Sternheimer parameters of
   the layers).
8. ACTS (A Common Tracking Software), `Core/src/Material/Interactions.cpp`, function
   `computeEnergyLossLandauSigma()`, https://github.com/acts-project/acts (cited in
   [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations), for the Gaussian width of the Landau
   distribution, sigma = 4 xi / (2 sqrt(2 ln 2))).
9. Geant4 Collaboration, "Physics Reference Manual", section "Fluctuations in energy loss", and the class
   `G4UniversalFluctuation`, https://geant4.web.cern.ch (cited in
   [Energy-loss fluctuations](propagation.md#energy-loss-fluctuations), for the Gaussian width of the energy loss).
