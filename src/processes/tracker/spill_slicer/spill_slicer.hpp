#pragma once

#include <common/utils/settings_checks.h>
#include <common/version.h>

#include <ufw/process.hpp>

namespace sand::tracker {

  /// Divides the tracker hits of the spill into slices, the groups of hits compatible in time. See the .cpp.
  class spill_slicer : public ufw::process {
   public:
    spill_slicer();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    // No default: the setting starts not set (common/utils/settings_checks.h) and comes from the key
    double m_margin{sand::utils::s_nan}; ///< Key margin: largest gap [ns] of a hit that joins a slice, >= 0
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::spill_slicer)
