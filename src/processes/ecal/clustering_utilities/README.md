# ECAL cluster quantities

`sand::ecal::clustering_utilities::calculate_quantities(hit& h)` recomputes a
cluster's observables from its reconstructed member cells. Call it after changing
`h.cells`, before using the derived quantities or running a new fit. Preclustering, splitting and merging call it after collecting the members of each output cluster.

Link against `sand_ecal_clustering` and include the header next to the implementation.

```cpp
#include <clustering_utilities/clustering_utilities.hpp>

sand::ecal::clustering_utilities::calculate_quantities(cluster);
```

## Inputs and outputs

The caller supplies a nonempty collection of validated reconstructed cells with
positive energies, finite positions and times, and ordered time bounds.
Preclustering performs this validation and excludes zero-energy cells upstream.

| Field | Calculation | Unit |
| --- | --- | --- |
| `e` | Sum of cell energies | MeV |
| `centre()` | Energy-weighted mean position | mm |
| `t().best()` | Energy-weighted mean of cell best times | ns |
| `t().earliest()`, `t().latest()` | Energy-weighted means of the corresponding cell time bounds | ns |
| `time_span` | Maximum minus minimum cell best time | ns |
| `sigma[0..2]` | Corrected energy-weighted spatial standard deviations along x, y and z | mm |

For total energy $E=\sum_i E_i$, each coordinate and time component uses the mean

$$
\bar q=\frac{\sum_i E_i q_i}{E}.
$$

`time_span` uses the full range of member best times and is zero for a singleton.
`sigma` describes the spatial spread of member positions. The three values use
the same effective-sample correction as the legacy cluster calculation.

## Incremental mean and squared deviations

The function uses weighted Welford updates to compute means and spatial spread in
one pass. `mean_position` is a `pos_3d`, and `cell_position` references the cell's
existing `pos_3d`. Their difference is a `dir_3d`.

Before adding a cell with energy $e$, position $\mathbf p$ and coordinate $q$,
let $W$ be the accumulated energy, $\boldsymbol\mu$ the mean position and $S_q$
the accumulated energy-weighted squared deviations. Starting from zero, update

$$
\begin{aligned}
W' &= W+e, & \alpha &= \frac{e}{W'}, &
\boldsymbol\delta &= \mathbf p-\boldsymbol\mu, \\
\boldsymbol\mu' &= \boldsymbol\mu+\alpha\boldsymbol\delta, &
S_q' &= S_q+W\alpha\delta_q^2.
\end{aligned}
$$

The displacement is computed from the previous mean and used for both updates.
After the final cell, $S_q=\sum_i E_i(q_i-\bar q)^2$. The same incremental mean
update is applied separately to each time component. For the first cell,
$\alpha=1$, the mean becomes that cell's position and the squared deviations
remain zero.

## Spatial variance and energy-pair sum

The code accumulates the energy-pair sum $Q=\sum_{i<j}E_iE_j$ using the previous
total energy, before adding the current cell's energy to that total.

```cpp
sum_of_cell_energy_products += previous_total_energy * cell_energy;
```

Each new cell contributes its energy multiplied by every previous cell's energy.
Every distinct pair is counted exactly once. For three cells,
$Q=E_1E_2+(E_1+E_2)E_3=E_1E_2+E_1E_3+E_2E_3$. The mathematical sum is
independent of cell order. Floating-point rounding can introduce order-dependent
numerical differences.

The variance denominator is

$$
D=2Q=E^2-\sum_i E_i^2.
$$

For $D>0$, the function computes

$$
\sigma_q^2=\frac{E\max(0,S_q)}{D},\qquad
\sigma_q=\sqrt{\sigma_q^2}.
$$

For $D=0$, including a singleton, it assigns zero spatial spread.

The formula is algebraically equivalent to multiplying the energy-weighted
variance $S_q/E$ by $N_{\mathrm{eff}}/(N_{\mathrm{eff}}-1)$, where
$N_{\mathrm{eff}}=E^2/\sum_i E_i^2$. This is the normalization used by the legacy
cluster calculation. [Legacy source](https://github.com/DUNE/sandreco/blob/develop/src/SANDClustering.cpp)

All accumulation uses `double`. Welford updates avoid subtracting the squared
mean from the mean squared coordinate. Accumulating positive energy-pair products
avoids the cancellation in the equivalent denominator expression when one cell
dominates the total energy.

## Fit lifecycle and errors

Recalculation replaces the `reco::hit` base state with the computed centre and
time, sets direction and transverse width to NaN, resets `apex` to NaN and sets
`fit` to `hit::fit_status::not_run`. Run the appropriate fit after recalculation
to obtain those fitted observables. The caller manages membership, source digit
window and detector topology separately.

The function reports an error through `UFW_ERROR` for an empty cluster or
nonfinite final energy, times, time span, centroid or spatial spreads. Selection
and validation of individual cells happen upstream.
