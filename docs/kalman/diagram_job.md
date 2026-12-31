# Kalman filter: job flow

What a job configures and builds before a reconstruction module fits a track with the Kalman library: the global data
of the `"globals"` section, built once per job, and the setup of the fits, made from them. `daf_fit()` is called by the
track finder; the tracks are fitted by `track_fitter`. Details in [usage.md](usage.md); this page is rendered by
GitLab only and is not part of the Doxygen documentation.

```mermaid
flowchart TD
    CFG[Job configuration, globals section] --> TGEO[sand root_tgeomanager, the geometry]
    CFG --> PT[sand particle_table with the light nuclei]
    TGEO --> GEO[sand geoinfo, field from the field_model key, tracker_info with the station layers]
    TGEO --> MT[sand material_table, properties of every material]
    CFG --> PROP[tracker_kalman: max_step, with the field and the material]
    CFG --> ENG[Kalman engine, daf settings]
    CFG --> CAL[tracker_calibration, the constants of the wires]
    CFG --> MAT
    GEO -->|tracker_info| MAT[tracker_material, the layers of the stations]
    MT --> MAT
    GEO -->|field| PROP
    MAT -->|material| PROP
    PROP -->|propagation| SET[fit_setup: field, material, max_step, daf settings]
    ENG --> SET
    PT -->|at| TRK[kalman track with the particle and the sites with their candidates]
    CAL -->|at the wire of each candidate| TRK
    TRK --> FIT[daf_fit with the seed, once per track]
    SET --> FIT
    FIT --> RES[daf_outcome, and daf_result in the track]
    RES --> CAND[track_candidate, the output of the track finder]
    CAND --> FITTER[track_fitter]
    PROP -->|propagation| FITTER
    CAL --> FITTER
    PT --> FITTER
    FITTER --> TT[tracker track, three fits]
```
