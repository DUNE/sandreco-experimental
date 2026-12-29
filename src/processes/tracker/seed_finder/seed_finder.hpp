#pragma once

#include <common/version.h>

#include <ufw/process.hpp>

#include <cstddef>

namespace sand::tracker {

  /// Track seeds from station points in each time window of the tracker, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    seed_finder();
    /// No keys of its own; builds the global sand::tracker::seeding::seed_builder, so that its errors stop the job here
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    std::size_t m_quality_failed{0}; ///< Seeds dropped by seeding::seed_quality() in the job, the sum of each call
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
