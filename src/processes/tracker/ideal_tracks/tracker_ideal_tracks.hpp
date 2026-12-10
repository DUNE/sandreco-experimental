#pragma once

#include <kalman/particle.hpp>
#include <kalman/session.hpp>

#include <tracker/digi.h>
#include <tracker/hit.h>
#include <tracker/track.h>

#include <ufw/process.hpp>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /// Tracks of the true charged particles from the truth of the digits, fitted with the Kalman engine. See the .cpp.
  class tracker_ideal_tracks : public ufw::process {
   public:
    /// Direction of the fits: the configuration key "direction"
    enum class direction_rule {
      along,      ///< Along the motion, seed on the first site the particle crosses
      against,    ///< Against the motion, seed on the last site
      truth_rule, ///< Against the motion if the true particle stops in the tracker, along it otherwise
    };

    /// Reason stored in a track of an electron or positron, which is not fitted
    static constexpr const char* s_electron_reason =
        "not fitted: electron and positron hypotheses are not supported until the electron energy-loss model exists "
        "(issue 174)";

    /// Reason stored in a track whose particle has no true state on the site of the seed, which is not fitted
    static constexpr const char* s_no_seed_reason =
        "not fitted: the true particle has no state on the plane of the site of the seed";

    tracker_ideal_tracks();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    std::size_t m_min_hits{};      ///< Minimum number of digits owned by a particle for a track
    double m_sigma_position{};     ///< Seed smearing of x and y [mm]
    double m_sigma_slope{};        ///< Seed smearing of tx and ty
    double m_sigma_qop_relative{}; ///< Seed smearing of q/p, relative to |q/p|
    double m_sigma_time{};         ///< Seed smearing of t [ns]
    std::vector<int> m_hypotheses; ///< Configured hypotheses (positive PDG codes); empty: the true particle's
    direction_rule m_direction{direction_rule::truth_rule}; ///< Direction of the fits

    sand::tracker::kalman::session m_kf; ///< Session of the fits, made at the first event

    // Totals of the job, logged at each event
    std::size_t m_tracks{};    ///< Tracks made
    std::size_t m_fitted{};    ///< Tracks whose fit succeeded
    std::size_t m_failed{};    ///< Tracks whose fit failed
    std::size_t m_electrons{}; ///< Tracks of electrons and positrons, not fitted
    std::size_t m_no_seed{};   ///< Tracks without a true state on the site of the seed, not fitted
    std::size_t m_truncated{}; ///< Tracks cut where the particle turns back in z
    std::size_t m_against{};   ///< Tracks fitted (or not fitted) against the motion
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::tracker_ideal_tracks)
