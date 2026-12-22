#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include <ecal/hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    using groups = std::vector<std::vector<std::size_t>>;

    bool close(double actual, double expected) {
      return std::isfinite(actual) && std::abs(actual - expected) <= 1.e-9 * std::max(1.0, std::abs(expected));
    }

    bool same_value(double actual, double expected) {
      return actual == expected || (std::isnan(actual) && std::isnan(expected));
    }

    groups fixture_groups(ufw::context_id context) {
      switch (context) {
      case 0:
        return {};
      case 1:
        return {{0}};
      case 2:
      case 20:
        return {{0, 1}, {2}};
      case 3:
        return {{0, 1, 2}};
      case 4:
        return {{0, 2}, {1}};
      case 19: // Interleaved slices retain the original seed order: AB, D, C.
        return {{0, 2}, {1}, {3}};
      case 5:
      case 7:
      case 8:
      case 10:
      case 11:
      case 12:
      case 13:
      case 14:
      case 17:
        return {{0}, {1}};
      case 6:
      case 9:
      case 15:
      case 16:
      case 18:
      case 21: // 300 mm < configured 350 mm
      case 22: // 3 ns < configured 4 ns
        return {{0, 1}};
      default:
        UFW_ERROR("Unknown merge test context");
      }
    }

    bool same_time(const reco::timerange& a, const reco::timerange& b) {
      return a.best() == b.best() && a.earliest() == b.earliest() && a.latest() == b.latest();
    }

    bool same_digit(const ecal::digit& a, const ecal::digit& b) {
      return a.channel() == b.channel() && same_value(a.tdc(), b.tdc()) && same_value(a.adc(), b.adc())
          && same_value(a.tot(), b.tot()) && a.data_source() == b.data_source()
          && a.true_hits().size() == b.true_hits().size();
    }

    bool same_cell(const ecal::reco_cell& a, const ecal::reco_cell& b) {
      return a.position == b.position && a.e == b.e && same_time(a.time, b.time) && a.begin_present == b.begin_present
          && a.end_present == b.end_present
          && a.cell_has_competing_complete_pairs == b.cell_has_competing_complete_pairs
          && a.n_complete_candidates_in_cell == b.n_complete_candidates_in_cell
          && a.originally_incomplete == b.originally_incomplete && same_digit(a.begin, b.begin)
          && same_digit(a.end, b.end);
    }

    struct cell_occurrence {
      const reco::timerange& window;
      const ecal::reco_cell& cell;

      bool operator== (const cell_occurrence& other) const {
        return same_time(window, other.window) && same_cell(cell, other.cell);
      }
    };

    std::vector<cell_occurrence> collect_cells(const ecal::ecal_hits& hits) {
      std::vector<cell_occurrence> cells;
      for (const auto& hit : hits) {
        for (const auto& cell : hit.cells) {
          cells.push_back({hit.digit_window, cell});
        }
      }
      return cells;
    }

    void check_split_input(const ecal::ecal_hits& input, const ecal::ecal_hits& output) {
      const auto before = collect_cells(input);
      const auto after  = collect_cells(output);
      // Merging can reorder cells. Count every occurrence, even when channel IDs repeat.
      UFW_ASSERT(std::is_permutation(before.begin(), before.end(), after.begin(), after.end()),
                 "Merge lost, duplicated or changed a cell or its digit window");
    }

    void check_quantities(const ecal::hit& hit) {
      UFW_ASSERT(!hit.cells.empty(), "Merge produced an empty cluster");
      double energy         = 0.0;
      double squared_energy = 0.0;
      std::array<double, 3> weighted_position{};
      std::array<double, 3> weighted_time{};
      double minimum_time = hit.cells.front().time.best();
      double maximum_time = minimum_time;
      for (const auto& cell : hit.cells) {
        energy += cell.e;
        squared_energy += cell.e * cell.e;
        const std::array<double, 3> position{cell.position.x(), cell.position.y(), cell.position.z()};
        const std::array<double, 3> time{cell.time.best(), cell.time.earliest(), cell.time.latest()};
        for (std::size_t axis = 0; axis < 3; ++axis) {
          weighted_position[axis] += cell.e * position[axis];
          weighted_time[axis] += cell.e * time[axis];
        }
        minimum_time = std::min(minimum_time, cell.time.best());
        maximum_time = std::max(maximum_time, cell.time.best());
      }
      const std::array<double, 3> actual_position{hit.centre().x(), hit.centre().y(), hit.centre().z()};
      const std::array<double, 3> actual_time{hit.t().best(), hit.t().earliest(), hit.t().latest()};
      for (std::size_t axis = 0; axis < 3; ++axis) {
        const double mean         = weighted_position[axis] / energy;
        double squared_deviations = 0.0;
        for (const auto& cell : hit.cells) {
          const std::array<double, 3> position{cell.position.x(), cell.position.y(), cell.position.z()};
          const double delta = position[axis] - mean;
          squared_deviations += cell.e * delta * delta;
        }
        const double denominator = energy * energy - squared_energy;
        const double sigma       = denominator > 0.0 ? std::sqrt(energy * squared_deviations / denominator) : 0.0;
        UFW_ASSERT(close(actual_position[axis], mean) && close(actual_time[axis], weighted_time[axis] / energy)
                       && close(hit.sigma[axis], sigma),
                   "Incorrect merged position, time or spatial spread");
      }
      UFW_ASSERT(close(hit.e, energy) && close(hit.time_span, maximum_time - minimum_time),
                 "Incorrect merged energy or time span");
    }

    void check_groups(const ecal::ecal_hits& input, const ecal::ecal_hits& output, const groups& expected) {
      UFW_ASSERT(output.size() == expected.size(), "Incorrect number of merged clusters");
      for (std::size_t group = 0; group < expected.size(); ++group) {
        const auto& hit  = output[group];
        const auto& seed = input.at(expected[group].front());
        UFW_ASSERT(same_time(hit.digit_window, seed.digit_window), "Merge changed the seed digit window");
        std::size_t cell_index = 0;
        bool barrel            = false;
        bool endcap            = false;
        for (const auto index : expected[group]) {
          const auto& member = input.at(index);
          barrel |= member.type == ecal::hit::topology::barrel || member.type == ecal::hit::topology::mixed;
          endcap |= member.type == ecal::hit::topology::endcap || member.type == ecal::hit::topology::mixed;
          for (const auto& cell : member.cells) {
            UFW_ASSERT(cell_index < hit.cells.size() && same_cell(hit.cells[cell_index], cell),
                       "Incorrect cell, digit metadata or order in merged cluster {}", group);
            ++cell_index;
          }
        }
        UFW_ASSERT(cell_index == hit.cells.size(), "Unexpected extra cells in merged cluster {}", group);
        auto topology = ecal::hit::topology::unknown;
        if (barrel) {
          topology = ecal::hit::topology::barrel;
        }
        if (endcap) {
          topology = barrel ? ecal::hit::topology::mixed : ecal::hit::topology::endcap;
        }
        UFW_ASSERT(hit.type == topology, "Incorrect merged topology");

        if (expected[group].size() == 1) {
          UFW_ASSERT(hit.fit == seed.fit, "Merge changed the fit status of a surviving single cluster");
          const std::array<double, 7> actual_fit{hit.axis().x(), hit.axis().y(), hit.axis().z(), hit.width(),
                                                 hit.apex.x(),   hit.apex.y(),   hit.apex.z()};
          const std::array<double, 7> expected_fit{seed.axis().x(), seed.axis().y(), seed.axis().z(), seed.width(),
                                                   seed.apex.x(),   seed.apex.y(),   seed.apex.z()};
          for (std::size_t i = 0; i < actual_fit.size(); ++i) {
            UFW_ASSERT(same_value(actual_fit[i], expected_fit[i]), "Merge changed a surviving cluster fit field");
          }
        } else {
          UFW_ASSERT(hit.fit == ecal::hit::fit_status::not_run && std::isnan(hit.axis().x())
                         && std::isnan(hit.axis().y()) && std::isnan(hit.axis().z()) && std::isnan(hit.width())
                         && std::isnan(hit.apex.x()) && std::isnan(hit.apex.y()) && std::isnan(hit.apex.z()),
                     "Merged cluster retained a stale fit");
        }
      }
    }

  } // namespace

  class ecal_merge : public ufw::process {
   public:
    ecal_merge() : process({{"input", "sand::ecal::ecal_hits"}, {"hits", "sand::ecal::ecal_hits"}}, {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_split_input = cfg.value("split_input", m_split_input);
    }

    // Both jobs run sand::ecal::merge once per event. The checker receives the input and output.
    //
    // 211  Artificial input (default or modified cut thresholds) -> fixture_groups(case) -> check_groups()
    //      We specify which clusters must merge in each case, e.g. case 2 must give [A+B, C].
    //      Check the cuts, seed order, cell order, topology and fit handling.
    // 210  Input from split -> check_split_input()
    //      We have no predefined answer for which split clusters should merge in each event.
    //      Check that every cell stays in its original digit window, with no losses or duplicates.
    //
    // Both -> For each output cluster, check_quantities() checks its energy against the sum of its cell energies,
    //         plus its position, time, time span and spatial spreads.
    //         Per event, sum(input cluster energies) == sum(output cluster energies) within rounding tolerance.
    //         A (10 MeV) + B (15 MeV) -> AB (25 MeV).
    void run() override {
      const auto& input  = get<ecal::ecal_hits>("input");
      const auto& output = get<ecal::ecal_hits>("hits");
      UFW_ASSERT(&input != &output && output.size() <= input.size(), "Incorrect merge output collection or size");
      if (m_split_input) {
        check_split_input(input, output);
      } else {
        check_groups(input, output, fixture_groups(ufw::context::current()->id()));
        for (const auto& hit : input) {
          UFW_ASSERT(hit.fit == ecal::hit::fit_status::success && hit.axis() == dir_3d(1.0, 0.0, 0.0)
                         && hit.width() == 4.0 && hit.apex == pos_3d(1.0, 2.0, 3.0),
                     "Merge modified the input clusters");
        }
      }

      double input_energy  = 0.0;
      double output_energy = 0.0;
      for (const auto& hit : input) {
        input_energy += hit.e;
      }
      for (const auto& hit : output) {
        check_quantities(hit);
        output_energy += hit.e;
      }
      UFW_ASSERT(close(output_energy, input_energy), "Merge did not conserve total energy");
    }

   private:
    bool m_split_input = false;
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_merge)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_merge)
