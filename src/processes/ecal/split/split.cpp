#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include <clustering_utilities/clustering_utilities.hpp>
#include <ecal/hit.h>

#include <ufw/factory.hpp>

#include "split.hpp"

namespace sand::ecal {

  namespace {

    struct timing_summary {
      double mean;
      double spread_squared;
    };

    timing_summary summarize_times(const std::vector<reco_cell>& cells, bool begin) {
      double charge_sum         = 0.0;
      double charge_squared_sum = 0.0;
      double weighted_time      = 0.0;
      const double origin       = cells.front().time.best();
      for (const auto& cell : cells) {
        const double charge = begin ? cell.begin.adc() : cell.end.adc();
        if (!std::isfinite(charge) || charge < 0.0 || !std::isfinite(cell.time.best())) {
          UFW_ERROR("ECAL split: charges must be finite and nonnegative, and cell times must be finite");
        }
        charge_sum += charge;
        charge_squared_sum += charge * charge;
        // Subtract a common origin to keep large absolute event times out of the sums.
        weighted_time += charge * (cell.time.best() - origin);
      }
      if (charge_sum == 0.0) {
        UFW_ERROR("ECAL split: each readout end must have positive total charge");
      }
      const double mean = origin + weighted_time / charge_sum;
      double variance   = 0.0;
      for (const auto& cell : cells) {
        const double charge = begin ? cell.begin.adc() : cell.end.adc();
        const double delta  = cell.time.best() - mean;
        variance += charge * delta * delta;
      }
      variance /= charge_sum;

      // Preserve the legacy normalization: spread^2 = variance * (Neff - 1),
      // where Neff = (sum ADC)^2 / sum ADC^2. This is not the usual unbiased variance.
      const double factor = std::max(0.0, charge_sum * charge_sum / charge_squared_sum - 1.0);
      return {mean, variance * factor};
    }

  } // namespace

  split::split() : process({{"hits", "sand::ecal::ecal_hits"}}, {{"hits", "sand::ecal::ecal_hits"}}) {}

  void split::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_time_spread_threshold_ns = cfg.value("time_spread_threshold_ns", m_time_spread_threshold_ns);
    m_print_output             = cfg.value("print_output", m_print_output);
    if (!std::isfinite(m_time_spread_threshold_ns) || m_time_spread_threshold_ns < 0.0) {
      UFW_ERROR("ECAL split: time_spread_threshold_ns must be finite and nonnegative");
    }
  }

  void split::run() {
    const auto& input = get<ecal_hits>("hits");
    auto& output      = set<ecal_hits>("hits");

    std::vector<hit> clusters(input.begin(), input.end());
    bool did_split;
    do {
      did_split = false;
      std::vector<hit> next;
      for (auto& cluster : clusters) {
        if (cluster.cells.size() < 2) {
          next.push_back(std::move(cluster));
          continue;
        }

        // reco_cell_builder already removes fibre propagation time. For a complete
        // pair, both corrected end times equal cell.time.best(). The ADC weights
        // still differ between ends, so their cluster mean times can differ.
        const auto begin    = summarize_times(cluster.cells, true);
        const auto end      = summarize_times(cluster.cells, false);
        const double spread = std::sqrt(begin.spread_squared + end.spread_squared);
        if (spread <= m_time_spread_threshold_ns) {
          next.push_back(std::move(cluster));
          continue;
        }

        // quadrant order: (++), (+-), (-+), (--). Equality goes to '-'.
        std::array<std::vector<reco_cell>, 4> groups;
        for (const auto& cell : cluster.cells) {
          const std::size_t quadrant = (cell.time.best() > begin.mean ? 0 : 2) + (cell.time.best() > end.mean ? 0 : 1);
          groups[quadrant].push_back(cell);
        }
        const auto nonempty =
            std::count_if(groups.begin(), groups.end(), [](const auto& group) { return !group.empty(); });
        if (nonempty < 2) {
          // A split must make progress; never repeat an unchanged cluster forever.
          next.push_back(std::move(cluster));
          continue;
        }
        did_split = true;
        for (auto& group : groups) {
          if (!group.empty()) {
            hit child;
            child.cells        = std::move(group);
            child.type         = cluster.type;
            child.digit_window = cluster.digit_window;
            clustering_utilities::calculate_quantities(child);
            next.push_back(std::move(child));
          }
        }
      }
      clusters = std::move(next);
      // Repeat until all children pass the cut. Every real split reduces group size.
    } while (did_split);

    output.clear();
    for (auto& cluster : clusters) {
      output.push_back(std::move(cluster));
    }
    UFW_DEBUG("ECAL split: {} final clusters", output.size());
    if (m_print_output) {
      for (std::size_t i = 0; i < output.size(); ++i) {
        const auto& cluster = output[i];
        UFW_INFO("  split cluster {}: {} cells, E={} MeV, centre={} mm, time={} ns, digit window=[{}, {}) ns", i,
                 cluster.cells.size(), cluster.e, cluster.centre(), cluster.t(), cluster.digit_window.earliest(),
                 cluster.digit_window.latest());
      }
    }
  }

} // namespace sand::ecal

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::ecal::split)
