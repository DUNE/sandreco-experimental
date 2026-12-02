# Kalman filter: fit flow

What `daf_fit()`, called by `session::fit()`, does with one track, in the order of `src/data/tracker/kalman/daf.cpp`:
the checks, the initial weights, one pass of forward filter and smoother per temperature, the extra passes at T = 1
until the weights converge, the final pass and the `daf_status` of the outcome. A wire digit gives two candidates,
one per side, and other digits on the same plane are more candidates of the same site. Details in [daf.md](daf.md);
this page is rendered by GitLab only and is not part of the Doxygen documentation.

```mermaid
flowchart TD
    subgraph PASS [One pass at temperature T]
        PROP[Propagate to the next site with the field and the material step] --> PRED[Predicted state and covariance]
        PRED --> UPD[Update with each candidate above min_weight, weight w, variance T V over w]
        UPD --> MORE{More sites}
        MORE -->|yes| PROP
        MORE -->|no| SMO[Smoother over the pass]
    end
    IN[Track with its sites and candidates, seed state with covariance] --> CHK{Settings, input and seed covariance valid}
    CHK -->|no| BAD[daf_status invalid_config, invalid_input or not_positive_definite]
    CHK -->|yes| W0[Initial weights, equal or from the prediction of the seed]
    W0 --> PROP
    SMO --> NEXT{More temperatures in the schedule}
    NEXT -->|yes| WT[Weights at the next temperature from the smoothed residuals]
    WT --> PROP
    NEXT -->|no| CONV{Weights at T = 1 changed by less than convergence_threshold}
    CONV -->|no, and fewer than max_iterations extra passes| W1[Weights at T = 1 from the smoothed residuals]
    W1 --> PROP
    CONV -->|yes, or max_iterations reached| FPS{final_prior_scale above 1}
    FPS -->|yes| FIN[Final pass at T = 1 with the weights fixed and the seed covariance times final_prior_scale]
    FPS -->|no| RES[daf_result with smoothed states, weights, residuals, chi2, ndf, converged flag]
    FIN --> RES
    RES --> OK[daf_status ok]
    PROP -.->|propagation fails| FAIL[daf_status propagation_failed, not_positive_definite or no_measurements]
    SMO -.->|covariance not positive definite| FAIL
```
