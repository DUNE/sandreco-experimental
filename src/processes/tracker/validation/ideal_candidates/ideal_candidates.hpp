#pragma once

#include <common/utils/settings_checks.h>
#include <tracker/state.h>
#include <tracker/track_candidate.h>

#include <ufw/process.hpp>

#include <cstddef>

namespace sand::tracker {

  /// Track candidates of the true charged particles, with the hits assigned by the Monte Carlo truth. See the .cpp.
  class ideal_candidates : public ufw::process {
   public:
    ideal_candidates();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// The state moved by one random error for each parameter, with the covariance of these errors
    state smear(state smeared) const;

    // Not set until configure()
    std::size_t m_min_hits{sand::utils::s_unset_count}; ///< Least number of hits of a candidate
    double m_sigma_position{sand::utils::s_nan};        ///< Error of x and y [mm]
    double m_sigma_slope{sand::utils::s_nan};           ///< Error of tx and ty
    double m_sigma_qop_relative{sand::utils::s_nan};    ///< Error of q/p, relative to |q/p|
    double m_sigma_time{sand::utils::s_nan};            ///< Error of t [ns]

    // Totals of the job, for the log
    std::size_t m_candidates{0};    ///< Candidates made
    std::size_t m_without_state{0}; ///< Particles without a true state on their last plane
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::ideal_candidates)
