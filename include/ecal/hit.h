#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include <common/hit.h>
#include <ecal/reco_cell.h>

namespace sand::ecal {

  /// @brief Reconstructed ECAL cluster called hit.
  ///
  /// reco::hit stores the energy-weighted centroid [mm] and time [ns],
  /// fitted direction and transverse RMS width [mm]. Uncomputed quantities are NaN.
  /// Hits are saved in ecal_hits_store() and can be accessed through ecal_hits_index keys.
  struct hit : public reco::hit {
    enum class topology { unknown, barrel, endcap, mixed };

    enum class fit_status { not_run, insufficient_points, failed, success };

    hit() : reco::hit(pos_3d(NAN, NAN, NAN), dir_3d(NAN, NAN, NAN), reco::timerange(), NAN) {}

    /// @note Call this function after modifying the cluster and before fitting.
    /// Recomputes the cluster observables from the current cells and clears any previous fit.
    void calculate_quantities();

    /// reconstructed cells composing the hit (and corresponding digit pairs)
    std::vector<reco_cell> cells;

    /// Source digit window [ns], with [earliest, latest) membership, different from t().
    /// Preserve it during splitting and merging routines and keep clusters from different windows separate.
    reco::timerange digit_window;

    /// Total reconstructed deposited energy [MeV].
    double e = NAN;

    /// Full range of member reconstructed best times [ns], max(cell.time.best()) - min(cell.time.best()).
    /// Zero for a singleton.
    double time_span = NAN;

    /// Energy-weighted spatial standard deviations [mm] in x, y, z, with Neff/(Neff-1) correction.
    /// Member spread, not centroid uncertainty; zero for a singleton.
    std::array<double, 3> sigma = {NAN, NAN, NAN};

    /// Fitted cluster starting point [mm].
    pos_3d apex = {NAN, NAN, NAN};

    /// Detector topology; preclustering never produces mixed clusters.
    topology type = topology::unknown;

    /// Direction and apex fit status; reset to not_run when cells change.
    fit_status fit = fit_status::not_run;
  };

  inline void hit::calculate_quantities() {
    if (cells.empty()) {
      UFW_ERROR("ECAL clustering: cannot calculate quantities for an empty cluster");
    }
    double total_energy                               = 0.0;
    double sum_of_cell_energy_products                = 0.0;
    double best_time_ns                               = 0.0;
    double earliest_time_ns                           = 0.0;
    double latest_time_ns                             = 0.0;
    double minimum_time_ns                            = cells.front().time.best();
    double maximum_time_ns                            = minimum_time_ns;
    std::array<double, 3> mean_position               = {};
    std::array<double, 3> weighted_squared_deviations = {};
    for (const auto& cell : cells) {
      const double cell_energy           = cell.e;
      const double previous_total_energy = total_energy;
      sum_of_cell_energy_products += previous_total_energy * cell_energy;
      total_energy += cell_energy;
      const double cell_energy_fraction         = cell_energy / total_energy;
      const std::array<double, 3> cell_position = {cell.position.x(), cell.position.y(), cell.position.z()};
      for (std::size_t axis = 0; axis < mean_position.size(); ++axis) {
        const double position_difference = cell_position[axis] - mean_position[axis];
        mean_position[axis] += cell_energy_fraction * position_difference;
        weighted_squared_deviations[axis] +=
            previous_total_energy * cell_energy_fraction * position_difference * position_difference;
      }
      minimum_time_ns = std::min(minimum_time_ns, cell.time.best());
      maximum_time_ns = std::max(maximum_time_ns, cell.time.best());
      best_time_ns += cell_energy_fraction * (cell.time.best() - best_time_ns);
      earliest_time_ns += cell_energy_fraction * (cell.time.earliest() - earliest_time_ns);
      latest_time_ns += cell_energy_fraction * (cell.time.latest() - latest_time_ns);
    }

    e         = total_energy;
    time_span = maximum_time_ns - minimum_time_ns;
    if (!std::isfinite(e) || !std::isfinite(best_time_ns) || !std::isfinite(time_span)
        || !std::isfinite(earliest_time_ns) || !std::isfinite(latest_time_ns)) {
      UFW_ERROR("ECAL clustering: cluster properties exceed the finite numeric range");
    }

    // D = 2 * sum_{i<j} E_i E_j = E^2 - sum_i E_i^2, evaluated without subtraction.
    const double variance_denominator = 2.0 * sum_of_cell_energy_products;
    for (std::size_t axis = 0; axis < mean_position.size(); ++axis) {
      const double position_variance = variance_denominator > 0.0 ? std::max(0.0, weighted_squared_deviations[axis])
                                                                        * total_energy / variance_denominator
                                                                  : 0.0;
      sigma[axis]                    = std::sqrt(position_variance);
      if (!std::isfinite(mean_position[axis]) || !std::isfinite(sigma[axis])) {
        UFW_ERROR("ECAL clustering: cluster properties exceed the finite numeric range");
      }
    }

    static_cast<reco::hit&>(*this) =
        reco::hit(pos_3d(mean_position[0], mean_position[1], mean_position[2]), dir_3d(NAN, NAN, NAN),
                  reco::timerange(best_time_ns, earliest_time_ns, latest_time_ns), NAN);
    apex = pos_3d(NAN, NAN, NAN);
    fit  = fit_status::not_run;
  }

} // namespace sand::ecal

SAND_SHARED_COLLECTION(sand::ecal, hit, ecal_hits)
