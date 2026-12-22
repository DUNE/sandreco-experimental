#pragma once

#include <tracker/digi.h>
#include <tracker/wire_hit.h>

#include <ufw/process.hpp>

namespace sand::tracker {

  /// Builds the store of tracker hits from the digits: one hit per digit, in digit order. See the .cpp.
  class tracker_hit_builder : public ufw::process {
   public:
    tracker_hit_builder();
    void run() override;
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::tracker_hit_builder)
