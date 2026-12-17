#include <algorithm>
#include <cmath>

#include <clustering_utilities/clustering_utilities.hpp>
#include <ecal/hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    bool close(double actual, double expected) {
      return std::isfinite(actual) && std::abs(actual - expected) < 1.e-10 * std::max(1.0, std::abs(expected));
    }

    void check_recalculation(ecal::hit reused) {
      ecal::clustering_utilities::calculate_quantities(reused);
      reused.cells.resize(1);
      auto& cell    = reused.cells.front();
      cell.e        = 3.0;
      cell.position = pos_3d(4.0, 8.0, 12.0);
      cell.time     = reco::timerange(4.0);
      static_cast<reco::hit&>(reused) =
          reco::hit(pos_3d(1.0, 2.0, 3.0), dir_3d(1.0, 0.0, 0.0), reco::timerange(2.0), 7.0);
      reused.apex = pos_3d(1.0, 2.0, 3.0);
      reused.fit  = ecal::hit::fit_status::success;
      ecal::clustering_utilities::calculate_quantities(reused);
      UFW_ASSERT(reused.e == 3.0 && reused.centre().x() == 4.0 && reused.t().best() == 4.0 && reused.time_span == 0.0
                     && reused.sigma[0] == 0.0 && reused.sigma[1] == 0.0 && reused.sigma[2] == 0.0
                     && std::isnan(reused.axis().x()) && std::isnan(reused.width()) && std::isnan(reused.apex.x())
                     && reused.fit == ecal::hit::fit_status::not_run && reused.type == ecal::hit::topology::barrel
                     && reused.digit_window.earliest() == 100.0 && reused.digit_window.best() == 150.0
                     && reused.digit_window.latest() == 200.0,
                 "Recalculation retained stale properties or changed cluster provenance");
    }

  } // namespace

  class ecal_split : public ufw::process {
   public:
    ecal_split() : process({{"preclusters", "sand::ecal::ecal_hits"}, {"hits", "sand::ecal::ecal_hits"}}, {}) {}

    void run() override {
      const auto& preclusters = get<ecal::ecal_hits>("preclusters");
      const auto& hits        = get<ecal::ecal_hits>("hits");
      UFW_ASSERT(&preclusters != &hits, "Split input and output must use separate collections");
      for (const auto& precluster : preclusters) {
        UFW_ASSERT(precluster.e == 12.0 && precluster.time_span == 7.0
                       && precluster.fit == ecal::hit::fit_status::success,
                   "Split modified the input precluster properties");
      }
      switch (ufw::context::current()->id()) {
      case 0:
        UFW_ASSERT(preclusters.size() == 4 && preclusters[0].cells.size() == 1 && preclusters[1].cells.size() == 2
                       && preclusters[2].cells.size() == 2 && preclusters[3].cells.size() == 2,
                   "Split modified the input precluster membership");
        UFW_ASSERT(hits.size() == 4 && hits[0].cells.size() == 1, "A cluster at or below threshold was split");
        for (const auto& hit : hits) {
          UFW_ASSERT(hit.e == 12.0 && hit.time_span == 7.0 && hit.fit == ecal::hit::fit_status::success,
                     "An unchanged cluster lost its original quantities");
        }
        check_recalculation(hits[2]);
        break;
      case 1:
        UFW_ASSERT(preclusters.size() == 2 && preclusters[0].cells.size() == 4 && preclusters[1].cells.size() == 3,
                   "Split modified the input precluster membership");
        UFW_ASSERT(hits.size() == 5 && hits[0].cells.size() == 2 && hits[1].cells.size() == 2,
                   "Expected two time groups and three singletons after repeated splitting");
        UFW_ASSERT(close(hits[0].e, 4.0) && close(hits[1].e, 8.0) && close(hits[1].centre().x(), 0.75)
                       && close(hits[1].t().best(), 0.75) && close(hits[1].t().earliest(), 0.65)
                       && close(hits[1].t().latest(), 0.85) && close(hits[1].sigma[0], std::sqrt(0.5))
                       && close(hits[1].sigma[1], std::sqrt(2.0)) && close(hits[1].sigma[2], std::sqrt(4.5)),
                   "Split children have incorrect energy-weighted observables");
        for (const auto& hit : hits) {
          UFW_ASSERT(hit.fit == ecal::hit::fit_status::not_run && std::isnan(hit.axis().x()) && std::isnan(hit.apex.x())
                         && std::isnan(hit.width()),
                     "Split child retained a stale fit");
        }
        for (std::size_t i = 0; i < 2; ++i) {
          const auto& hit = hits[i];
          UFW_ASSERT(hit.digit_window.earliest() == 100.0 && hit.digit_window.best() == 150.0
                         && hit.digit_window.latest() == 200.0 && hit.type == ecal::hit::topology::barrel
                         && hit.time_span == 1.0,
                     "Split child lost its source window, topology or time span");
        }
        for (std::size_t i = 2; i < hits.size(); ++i) {
          const auto& hit = hits[i];
          UFW_ASSERT(hit.cells.size() == 1 && hit.time_span == 0.0 && hit.sigma[0] == 0.0
                         && hit.digit_window.earliest() == 300.0 && hit.type == ecal::hit::topology::endcap,
                     "Repeated splitting lost a cell or its provenance");
        }
        UFW_ASSERT(hits[2].t().best() == 20.0 && hits[3].t().best() == 10.0 && hits[4].t().best() == 0.0,
                   "Incorrect ordering after repeated splitting");
        break;
      case 2:
        UFW_ASSERT(preclusters.size() == 2 && preclusters[0].cells.size() == 3 && preclusters[1].cells.size() == 2,
                   "Split modified the input precluster membership");
        UFW_ASSERT(hits.size() == 5 && hits[0].t().best() == 10.0 && hits[1].t().best() == 4.0
                       && hits[2].t().best() == 0.0,
                   "Incorrect ADC weighting or group order");
        UFW_ASSERT(hits[3].t().best() == 6.0 && hits[4].t().best() == 0.0 && hits[3].digit_window.earliest() == 300.0
                       && hits[4].digit_window.earliest() == 300.0,
                   "Incorrect threshold or window membership");
        break;
      default:
        UFW_ASSERT(false, "Unknown split test context");
      }
    }
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_split)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_split)
