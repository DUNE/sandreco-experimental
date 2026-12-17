#pragma once

#include <common/version.h>

#include <ufw/process.hpp>

namespace sand::ecal {

  /// Split preclusters with the legacy charge-weighted timing criterion.
  /// Requirement and product `hits` both have type sand::ecal::ecal_hits.
  /// Bind the requirement to `ecal_preclusters` and the product to `ecal_split_hits`.
  /// The pipeline configuration supplies both public collection names.
  /// Merge and fit consume successive stage outputs before final hit keys are created.
  /// Each child keeps its parent's digit window and has its observables recomputed.
  ///
  /// | Parameter | Default | Description |
  /// |-----------|---------|-------------|
  /// | time_spread_threshold_ns | 5.0 | Split when the combined legacy timing spread exceeds this value. |
  /// | print_output | false | Log final cluster sizes and properties. |
  class split : public ufw::process {
   public:
    split();

    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    double m_time_spread_threshold_ns = 5.0;
    bool m_print_output               = false;
  };

} // namespace sand::ecal

UFW_REGISTER_PROCESS(sand::ecal::split)
