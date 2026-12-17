#pragma once

#include <common/timerange.h>
#include <tracker/hit.h>

#include <ufw/process.hpp>

#include <cstddef>
#include <limits>

namespace sand::tracker {

  /// Time windows of the spill from the crossing intervals of the tracker hits, without changing the hits. See the .cpp.
  class spill_slicer : public ufw::process {
   public:
    spill_slicer();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    // No defaults: the settings start not set, NaN and 0, which make_time_windows() rejects, and come from the keys
    double m_margin{std::numeric_limits<double>::quiet_NaN()}; ///< Key margin: largest gap [ns] of a hit that joins
    std::size_t m_min_hits{0}; ///< Key min_hits: smallest number of hits of a window that is kept, >= 1
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::spill_slicer)
