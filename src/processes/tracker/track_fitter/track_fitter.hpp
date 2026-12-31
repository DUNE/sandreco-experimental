#pragma once

#include <common/version.h>

#include "annealing.hpp"

#include <tracker/track.h>

#include <common/utils/settings_checks.h>
#include <ufw/process.hpp>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /// Fits every track candidate as a muon, as a pion and as a proton. See the .cpp.
  class track_fitter : public ufw::process {
   public:
    track_fitter();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// One fit for each particle, with the weights of the planes fixed
    std::vector<track_fit> fit_as_every_particle(const std::vector<fit_plane>& planes, const smoothed_track& annealed,
                                                 double radiation_lengths);

    // Not set until configure()
    annealing_settings m_annealing{{}, sand::utils::s_nan, sand::utils::s_unset_int, sand::utils::s_nan};
    double m_prior_scale{sand::utils::s_nan}; ///< Factor on the covariance at the start of the three fits

    // Totals of the job, for the log
    std::size_t m_candidates{0};
    std::size_t m_failed_annealings{0}; ///< Candidates discarded because the annealing failed
    std::size_t m_without_fit{0};       ///< Candidates discarded because the three fits failed
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::track_fitter)
