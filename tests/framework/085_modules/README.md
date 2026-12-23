# 085_true_track_filler test

Runs `sand::common::true_track_filler` on the first 10 interactions of
`test/SAND_opt3_DRIFT1.sand-events-in-sand_inner_volume.2.edep.root` (one neutrino interaction per entry) and checks
that the `sand::mc::true_tracks` it produces are physically right, not just crash-free. The JSON is also the example
configuration of the module: `geoinfo` and the geometry in `globals`, the edep-sim file in `contexts.locals`, the
product `tracks` written by `tree_streamer`.

`sand::test::true_track_filler_test` checks, for every context:

- **Identity:** one track per edep-sim trajectory, primaries and secondaries (`TG4Event::Trajectories`, not the
  trajectory tree that the filler reads), no track id twice; `pdg`, `parent_id` and `p_start` equal to the
  trajectory; the tracks with `parent_id` -1 are exactly the primary particles tracked by Geant4
  (`TG4Event::Primaries`), with their PDG code.
- **Start and end:** `begin()` is the first trajectory point; `end()` is the last one, up to rounding; the first
  segment starts with the momentum of the first point and the last segment ends with the momentum of the last point.
- **Segments:** `sigma_xs` = 0; region one of the regions of the geometry (a `subdetector_t`); time interval
  ordered; momentum and time continue exactly from one segment to the next; the process is the one of the start
  point, and a segment starting at a cut (process −1) is never the first and the region changes across the cut; `dE`
  finite and `dE_vis` >= 0.
- **Regions:** `n_<detector>_segments` is the number of segments in the region of the detector; the entry into the
  first region is `begin()` and the exit from the last is `end()`, exactly; in every region the track enters, entry
  and exit are finite and in time order; in the others they are NaN.
- **Energy loss:** `dE()` is the energy at the first trajectory point minus the one at the last, with the mass of the
  particle, up to rounding.
- **Hits, per detector (tracker, ECAL, GRAIN):** as many hit keys as hits of the particle itself on its trajectory;
  `modules <= layers <= n_<detector>_hits <= keys`, layers and modules both 0 or both > 0 (tracker and ECAL);
  `n_grain_hits` equals the GRAIN keys; every key resolves to a hit whose first contributor is the track.
- **Visible energy:** the sum of `segment::dE_vis` over the segments equals the energy of all the hits of the particle
  itself (every hit collection); per detector, `n_<detector>_hits_family`, `dE_vis_<detector>` and
  `dE_vis_<detector>_secondary` equal the number and the energy of the hits of the particle and of its descendants
  walked independently; the family has at least as many hits as the particle itself; `dE_vis` equals the energy of
  the hits of the family in every hit collection.
- **Muons:** a muon with tracker or ECAL hits has at least one layer and a finite entry into that
  region. This fails on a geometry whose volume names the filler does not know.

The first failed check stops the job with `UFW_ERROR`, so the ctest fails. The output is written to
`test/true_tracks.root` under `ufw-basepath`.

Run: `ctest --test-dir build -R 085_true_track_filler --output-on-failure` (after configuring, building and
**installing**, since `ufwrun` loads the plugins from `/usr/local/lib64`). The job takes about 30 s in a Debug build,
almost all of it to build the ECAL maps of `geoinfo`.
