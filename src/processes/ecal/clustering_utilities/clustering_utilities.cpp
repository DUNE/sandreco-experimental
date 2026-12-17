#include <algorithm>
#include <array>
#include <cmath>

#include <ecal/clustering_utilities.hpp>

#include <ufw/utils.hpp>

namespace sand::ecal::clustering_utilities {

  void calculate_quantities(hit& h) {
    const auto& cells = h.cells;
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

    h.e         = total_energy;
    h.time_span = maximum_time_ns - minimum_time_ns;
    if (!std::isfinite(h.e) || !std::isfinite(best_time_ns) || !std::isfinite(h.time_span)
        || !std::isfinite(earliest_time_ns) || !std::isfinite(latest_time_ns)) {
      UFW_ERROR("ECAL clustering: cluster properties exceed the finite numeric range");
    }

    // D = 2 * sum_{i<j} E_i E_j = E^2 - sum_i E_i^2, evaluated without subtraction.
    const double variance_denominator = 2.0 * sum_of_cell_energy_products;
    for (std::size_t axis = 0; axis < mean_position.size(); ++axis) {
      const double position_variance = variance_denominator > 0.0 ? std::max(0.0, weighted_squared_deviations[axis])
                                                                        * total_energy / variance_denominator
                                                                  : 0.0;
      h.sigma[axis]                  = std::sqrt(position_variance);
      if (!std::isfinite(mean_position[axis]) || !std::isfinite(h.sigma[axis])) {
        UFW_ERROR("ECAL clustering: cluster properties exceed the finite numeric range");
      }
    }

    static_cast<reco::hit&>(h) =
        reco::hit(pos_3d(mean_position[0], mean_position[1], mean_position[2]), dir_3d(NAN, NAN, NAN),
                  reco::timerange(best_time_ns, earliest_time_ns, latest_time_ns), NAN);
    h.apex = pos_3d(NAN, NAN, NAN);
    h.fit  = hit::fit_status::not_run;
  }

} // namespace sand::ecal::clustering_utilities
