# Kalman filter: job flow

What a job configures and builds before a reconstruction module fits a track with the Kalman library: the global data
of the `"globals"` section, built once per job, the immutable engine that owns the material, and one session per
module and per thread with its own field and material probes. The conversions of the fitted track, dashed, are
planned and have no code yet. Details in [usage.md](usage.md); this page is rendered by GitLab only and is not part of
the Doxygen documentation.

```mermaid
flowchart TD
    CFG[Job configuration, globals section] --> TGEO[sand root_tgeomanager, the geometry]
    CFG --> PT[sand particle_table with the light nuclei]
    TGEO --> GEO[sand geoinfo, field from the field_model key, tracker_info with the station layers]
    TGEO --> MT[sand material_table, properties of every material]
    CFG --> ENG[Kalman engine, configured once and immutable, calibration, propagator and daf settings]
    GEO -->|field| ENG
    GEO -->|tracker_info| SMB[station_material_budget, built by the engine for the stations model]
    MT --> SMB
    SMB -->|owned by the engine| ENG
    ENG -->|make_session at the first event| SES[Session, one per module and per thread, field probe, material probe, copies of the settings]
    PT -->|hypothesis_from_pdg| TRK[kalman track with the particle hypothesis and the sites with their candidates]
    TRK --> FIT[session fit with the seed, once per track]
    SES --> FIT
    FIT --> RES[daf_outcome, and daf_result in the track]
    RES -.->|planned, no code yet| TT[tracker track]
    TT -.->|planned, no code yet| RT[sand reco track]
```
