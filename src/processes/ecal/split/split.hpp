#pragma once

#include <common/version.h>

#include <ufw/process.hpp>

namespace sand::ecal {

  /// Split preclusters with the legacy charge-weighted timing criterion.
  /// Output clusters keep the same sand::ecal::hit type and ecal_hits collection as preclustering.
  /// Bind requirement `hits` to `ecal_hits_store`; its contents are updated in place.
  /// No product is declared because ufw allows only one producer per variable.
  /// Run after preclustering and before any process creates keys referring to hits:
  /// splitting replaces the store contents and therefore invalidates earlier keys.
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
