#pragma once

#include <kalman/session.hpp>
#include <seeding/triplet_seeding.hpp>

#include <ufw/process.hpp>

namespace sand::tracker {

  /// Track seeds from station points in each time window of the tracker, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    seed_finder();
    /// No keys of its own; builds the global sand::tracker::seeding::seed_builder, so that its errors stop the job here
    void configure(const ufw::config& cfg) override;
    void run() override;

    /// The counters of the job: the fitted triplets dropped because seeding::seed_quality() failed
    const seeding::triplets::build_counters& counters() const { return m_counters; }

   private:
    sand::tracker::kalman::session m_session;     ///< Propagations and calibration of the engine
    seeding::triplets::build_counters m_counters; ///< Counters of the job, the sum of those of each call
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
