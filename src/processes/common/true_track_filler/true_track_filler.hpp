#pragma once

#include <common/true_track.h>

#include <ufw/process.hpp>

namespace sand::common {

  class true_track_filler : public ufw::process {
   public:
    true_track_filler();
    void run() override;
  };

} // namespace sand::common

UFW_REGISTER_PROCESS(sand::common::true_track_filler)
