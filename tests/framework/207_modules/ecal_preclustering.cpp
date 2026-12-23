#include <algorithm>
#include <cmath>

#include <ecal/hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    bool close(double actual, double expected) {
      return std::isfinite(actual) && std::abs(actual - expected) <= 1.e-10 * std::max(1.0, std::abs(expected));
    }

    void check_window(const ecal::hit& cluster, double earliest, double best, double latest) {
      UFW_ASSERT(cluster.digit_window.earliest() == earliest && cluster.digit_window.best() == best
                     && cluster.digit_window.latest() == latest,
                 "Precluster lost its original digit window");
    }

  } // namespace

  class ecal_preclustering : public ufw::process {
   public:
    ecal_preclustering() : process({{"reco_cells", "sand::ecal::reco_cells"}, {"hits", "sand::ecal::ecal_hits"}}, {}) {}

    void run() override {
      const auto& cells    = get<ecal::reco_cells>("reco_cells");
      const auto& clusters = get<ecal::ecal_hits>("hits");

      UFW_ASSERT(std::isnan(ecal::hit{}.time_span), "Default cluster time span must be unset");
      for (const auto& cluster : clusters) {
        if (cluster.cells.size() == 1) {
          UFW_ASSERT(cluster.time_span == 0.0 && cluster.sigma[0] == 0.0 && cluster.sigma[1] == 0.0
                         && cluster.sigma[2] == 0.0,
                     "Singleton cluster has a nonzero spread");
        }
      }

      switch (ufw::context::current()->id()) {
      case 0: {
        UFW_ASSERT(clusters.size() == 2 && clusters[0].cells.size() == 2, "Adjacent cells did not form one cluster");
        const auto& weighted = clusters[0];
        UFW_ASSERT(close(weighted.e, 8.0) && close(weighted.centre().x(), 25.0) && close(weighted.centre().y(), 35.0)
                       && close(weighted.centre().z(), 45.0) && close(weighted.t().best(), 35.0)
                       && close(weighted.t().earliest(), 34.9) && close(weighted.t().latest(), 35.1),
                   "Incorrect energy-weighted cluster observables");
        UFW_ASSERT(close(weighted.time_span, 20.0), "Precluster time span must use reconstructed best times");
        for (const auto sigma : weighted.sigma) {
          UFW_ASSERT(close(sigma, std::sqrt(200.0)), "Incorrect effective-sample correction");
        }
        UFW_ASSERT(std::isnan(weighted.axis().x()) && std::isnan(weighted.width()) && std::isnan(weighted.apex.x())
                       && weighted.fit == ecal::hit::fit_status::not_run,
                   "Preclustering must leave fitted observables unset");
        check_window(weighted, 100.0, 150.0, 200.0);
        UFW_ASSERT(cells[0].begin.tdc() == 130.0 && cells[1].begin.tdc() == 120.0, "Input order was modified");

        const auto& chain = clusters[1];
        check_window(chain, 200.0, 250.0, 300.0);
        UFW_ASSERT(chain.cells.size() == 4 && close(chain.e, 4.0), "Broken neighbour chain or lost repeated cell");
        const auto times =
            std::minmax({cells[2].time.best(), cells[3].time.best(), cells[4].time.best(), cells[5].time.best()});
        UFW_ASSERT(close(chain.time_span, times.second - times.first), "Incorrect neighbour chain time span");
        break;
      }
      case 1:
        UFW_ASSERT(clusters.size() == 3, "Incorrect window membership or excluded cell bridged two components");
        for (const auto& cluster : clusters) {
          UFW_ASSERT(cluster.cells.size() == 1, "An excluded cell entered a cluster");
        }
        check_window(clusters[0], 0.0, 50.0, 100.0);
        check_window(clusters[1], 0.0, 50.0, 100.0);
        check_window(clusters[2], 100.0, 150.0, 200.0);
        UFW_ASSERT((clusters[0].t().best() == 120.0 || clusters[1].t().best() == 120.0)
                       && clusters[2].t().best() == 80.0,
                   "Digit windows changed reconstructed times");
        break;
      case 2: {
        UFW_ASSERT(clusters.size() == 3, "Unexpected number of clusters across detector boundaries");
        auto count = [&](ecal::hit::topology type, std::size_t size) {
          return std::count_if(clusters.begin(), clusters.end(),
                               [&](const auto& hit) { return hit.type == type && hit.cells.size() == size; });
        };
        UFW_ASSERT(count(ecal::hit::topology::barrel, 2) == 1 && count(ecal::hit::topology::endcap, 2) == 1
                       && count(ecal::hit::topology::endcap, 1) == 1,
                   "Incorrect barrel or endcap connectivity");
        break;
      }
      default:
        UFW_ASSERT(false, "Unknown preclustering test context");
      }
    }
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_preclustering)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_preclustering)
