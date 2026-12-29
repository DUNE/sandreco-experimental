#pragma once

#include <common/timerange.h>
#include <common/utils/settings_checks.h>
#include <tracker/wire_hit.h>

#include <ufw/process.hpp>

namespace sand::tracker {

  /// Time windows of the spill from the crossing intervals of the tracker hits, without changing the hits. See the .cpp.
  class spill_slicer : public ufw::process {
   public:
    spill_slicer();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    // No default: the setting starts not set (common/utils/settings_checks.h) and comes from the key
    double m_margin{sand::utils::s_nan}; ///< Key margin: largest gap [ns] of a hit that joins a window, >= 0
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::spill_slicer)
