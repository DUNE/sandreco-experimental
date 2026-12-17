#include <utility>
#include <vector>

#include <ecal/hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    ecal::reco_cell cell(double time, double energy = 1.0, double begin_charge = 10.0, double end_charge = 10.0) {
      ecal::reco_cell result;
      result.begin         = ecal::digit(channel_id{}, time + 10.0, begin_charge, 0.0);
      result.end           = ecal::digit(channel_id{}, time + 20.0, end_charge, 0.0);
      result.begin_present = result.end_present = true;
      result.n_complete_candidates_in_cell      = 1;
      result.time                               = reco::timerange(time);
      result.e                                  = energy;
      result.position                           = pos_3d(time, 2.0 * time, 3.0 * time);
      return result;
    }

    ecal::hit cluster(std::vector<ecal::reco_cell> cells, double window_start = 100.0) {
      ecal::hit result;
      result.cells        = std::move(cells);
      result.type         = ecal::hit::topology::barrel;
      result.digit_window = reco::timerange(window_start + 50.0, window_start, window_start + 100.0);
      // Sentinels make it possible to detect changes to clusters that should pass through.
      result.e         = 12.0;
      result.time_span = 7.0;
      result.fit       = ecal::hit::fit_status::success;
      return result;
    }

  } // namespace

  class ecal_split_input : public ufw::process {
   public:
    ecal_split_input() : process({}, {{"hits", "sand::ecal::ecal_hits"}}) {}

    void run() override {
      auto& hits = set<ecal::ecal_hits>("hits");
      hits.clear();
      switch (ufw::context::current()->id()) {
      case 0:
        // Singleton, identical times, legacy spread sqrt(8) ns, and exactly 3 ns.
        hits.push_back(cluster({cell(0.0)}));
        hits.push_back(cluster({cell(10.0), cell(10.0)}));
        hits.push_back(cluster({cell(0.0), cell(4.0)}));
        hits.push_back(cluster({cell(0.0, 1.0, 10.0, 0.0), cell(6.0)}));
        break;
      case 1:
        // The second cluster needs two passes and has a cell exactly at the mean.
        hits.push_back(cluster({cell(0.0, 2.0), cell(1.0, 6.0), cell(20.0, 3.0), cell(21.0)}));
        hits.push_back(cluster({cell(0.0), cell(10.0), cell(20.0)}, 300.0));
        hits.back().type = ecal::hit::topology::endcap;
        break;
      case 2:
        // Different ADC weights place the middle cell between the two means.
        hits.push_back(cluster({cell(0.0, 1.0, 20.0, 2.0), cell(4.0), cell(10.0, 1.0, 2.0, 20.0)}));
        // This spread lies between the configured 3 ns and the default 5 ns.
        hits.push_back(cluster({cell(0.0), cell(6.0)}, 300.0));
        break;
      default:
        UFW_ASSERT(false, "Unknown split test context");
      }
    }
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_split_input)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_split_input)
