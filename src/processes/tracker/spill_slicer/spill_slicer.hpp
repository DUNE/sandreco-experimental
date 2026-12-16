#pragma once

#include <common/timerange.h>
#include <tracker/hit.h>

#include <ufw/process.hpp>

#include <cstddef>

namespace sand::tracker {

  /// Time windows of the spill from the crossing intervals of the tracker hits, without changing the hits. See the .cpp.
  class spill_slicer : public ufw::process {
   public:
    spill_slicer();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    double m_margin{};        ///< Key margin: largest gap [ns] between a window and a hit that joins it
    std::size_t m_min_hits{}; ///< Key min_hits: smallest number of hits of a window that is kept
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::spill_slicer)
