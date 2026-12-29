#pragma once

#include <common/version.h>

#include <ufw/process.hpp>

namespace sand::ecal {

  /// One legacy merge pass using the original seed and input order.
  /// Requirement and product `hits` both have type sand::ecal::ecal_hits.
  /// Bind them to `ecal_split_hits` and `ecal_merged_hits` in the pipeline.
  /// Candidates must have the same source digit window as their seed.
  /// Recalculation clears the fit of each merged cluster, if present.
  ///
  /// | Parameter | Default | Description |
  /// |-----------|---------|-------------|
  /// | max_distance_mm | 250.0 | Strict upper limit on 3D distance from the original seed centroid. |
  /// | max_time_difference_ns | 2.5 | Strict upper limit on the difference between seed and candidate best times. |
  class merge : public ufw::process {
   public:
    merge();

    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    double m_max_distance_mm        = 250.0;
    double m_max_time_difference_ns = 2.5;
  };

} // namespace sand::ecal

UFW_REGISTER_PROCESS(sand::ecal::merge)
