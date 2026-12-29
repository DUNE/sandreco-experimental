#pragma once

#include <common/version.h>

#include "point_triplets.hpp"
#include "time_fit.hpp"

#include <tracker/seed.h>
#include <tracker/spill_slice.h>

#include <ufw/process.hpp>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /// Finds the seeds of the tracks in each slice of the spill, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    seed_finder();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// The keys of the configuration
    struct settings {
      double max_point_chi2;
      triplet_settings triplets;
      time_fit_settings time_fit;
      double max_chi2_ndf;
    };

    static settings read_settings(const ufw::config& cfg);

    /// The seeds of a slice, the best first
    std::vector<seed> find_seeds(const tracker_hits& hits, const spill_slice& slice, std::size_t slice_index);

    /// Whether a fit is good enough for a seed: its chi2, and its time against the slice
    bool is_good(const time_fit& fit, const reco::timerange& interval) const;

    settings m_settings{};
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
