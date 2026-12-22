#include <array>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include <clustering_utilities/clustering_utilities.hpp>
#include <ecal/hit.h>

#include <ufw/factory.hpp>

#include "merge.hpp"

namespace sand::ecal {

  merge::merge() : process({{"hits", "sand::ecal::ecal_hits"}}, {{"hits", "sand::ecal::ecal_hits"}}) {}

  void merge::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_max_distance_mm        = cfg.value("max_distance_mm", m_max_distance_mm);
    m_max_time_difference_ns = cfg.value("max_time_difference_ns", m_max_time_difference_ns);
    if (!std::isfinite(m_max_distance_mm) || m_max_distance_mm < 0.0 || !std::isfinite(m_max_time_difference_ns)
        || m_max_time_difference_ns < 0.0) {
      UFW_ERROR("ECAL merge: distance and time limits must be finite and greater than or equal to zero");
    }
  }

  void merge::run() {
    const auto& input = get<ecal_hits>("hits");
    auto& output      = set<ecal_hits>("hits");
    // Keep input order within each slice, even when the spill interleaves windows.
    using window_key = std::array<double, 3>;
    std::map<window_key, std::vector<std::size_t>> slices;
    for (std::size_t i = 0; i < input.size(); ++i) {
      const auto& window = input[i].digit_window;
      // An unset window never matches another window. Leave its cluster unchanged.
      if (std::isnan(window.earliest()) || std::isnan(window.best()) || std::isnan(window.latest())) {
        continue;
      }
      slices[{window.earliest(), window.best(), window.latest()}].push_back(i);
    }

    std::vector<bool> claimed(input.size(), false);
    std::vector<std::vector<std::size_t>> members(input.size());
    for (const auto& [window, indices] : slices) {
      for (std::size_t i = 0; i < indices.size(); ++i) {
        const auto seed_index = indices[i];
        if (claimed[seed_index]) {
          continue;
        }
        const auto& seed         = input[seed_index];
        const auto seed_position = seed.centre();
        const double seed_time   = seed.t().best();

        // Compare only later clusters in this slice with the original seed.
        for (std::size_t j = i + 1; j < indices.size(); ++j) {
          const auto candidate_index = indices[j];
          if (claimed[candidate_index]) {
            continue;
          }
          const auto& candidate        = input[candidate_index];
          const double distance        = (seed_position - candidate.centre()).R();
          const double time_difference = std::abs(seed_time - candidate.t().best());
          if (distance < m_max_distance_mm && time_difference < m_max_time_difference_ns) {
            members[seed_index].push_back(candidate_index);
            claimed[candidate_index] = true;
          }
        }
      }
    }

    // Emit surviving seeds in spill order, independent of the order of the slices.
    ecal_hits merged_clusters;
    merged_clusters.reserve(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) {
      if (claimed[i]) {
        continue;
      }
      const auto& seed = input[i];
      hit merged       = seed;
      for (const auto j : members[i]) {
        const auto& candidate = input[j];
        merged.cells.insert(merged.cells.end(), candidate.cells.begin(), candidate.cells.end());
        if (merged.type == hit::topology::unknown) {
          merged.type = candidate.type;
        } else if (candidate.type != hit::topology::unknown && candidate.type != merged.type) {
          merged.type = hit::topology::mixed;
        }
      }

      if (merged.cells.size() != seed.cells.size()) {
        clustering_utilities::calculate_quantities(merged);
      }
      merged_clusters.push_back(std::move(merged));
    }

    output.swap(merged_clusters);
    UFW_DEBUG("ECAL merge: {} input clusters, {} output clusters", input.size(), output.size());
  }

} // namespace sand::ecal

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::ecal::merge)
