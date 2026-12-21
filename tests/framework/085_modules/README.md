# 085_true_track_filler test

Runs `sand::common::true_track_filler` on the first 10 interactions of
`test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root` (one neutrino interaction per entry) and checks
that the `sand::mc::true_tracks` it produces are physically right, not just crash-free. The JSON is also the example
configuration of the module: `geoinfo` and the geometry in `globals`, the edep-sim file in `contexts.locals`, the
product `tracks` written by `tree_streamer`.

`sand::test::true_track_filler_test` checks, for every context:

- **Identity:** one track per primary particle tracked by Geant4 (`TG4Event::Primaries`, not the trajectory tree
  that the filler reads), no track id twice; `pdg` and `p_start` equal to the primary particle.
- **Start and end:** `begin()` is the first trajectory point; `end()` is the last one, up to rounding; the first
  segment starts with the momentum of the first point and the last segment ends with the momentum of the last point.
- **Segments:** `sigma_xs` = 0; region code 0–9; time interval ordered; momentum and time continue exactly from one
  segment to the next; a cut (process −1) is never the last segment and the region changes across it.
- **Regions:** the lengths per region add up to `length()`; the entry into the first region is `begin()` and the
  exit from the last is `end()`, exactly; in every region the track enters, entry and exit are finite and in time
  order; in the others they are NaN.
- **Hits, per detector (tracker, ECAL, GRAIN):** as many hit keys as hits of the particle itself on its trajectory;
  `modules <= layers <= hits <= keys <= family hit segments`, with at least one module when there are hits (tracker
  and ECAL), `hits == keys` (GRAIN);
  `dE_vis_<d>_primary` equal to the energy of those hits; `dE_vis_<d>_secondary >= 0`; every key resolves to a hit
  whose first contributor is the track; `dE_vis` >= the sum of the six `dE_vis_<d>_*` (it also counts sensitive
  volumes outside SAND).
- **Muons:** a muon with tracker or ECAL hits has at least one of them in a layer and a finite entry into that
  region. This fails on a geometry whose volume names the filler does not know.

The first failed check stops the job with `UFW_ERROR`, so the ctest fails. The output is written to
`test/true_tracks.root` under `ufw-basepath`.

Run: `ctest --test-dir build -R 085_true_track_filler --output-on-failure` (after configuring, building and
**installing**, since `ufwrun` loads the plugins from `/usr/local/lib64`). The job takes about 30 s in a Debug build,
almost all of it to build the ECAL maps of `geoinfo`.
