#pragma once

#include <finding/finding.hpp>
#include <finding/road_daf.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/track.hpp>
#include <seeding/triplet_seeding.hpp>

#include <ufw/process.hpp>

#include <cstddef>
#include <vector>

namespace sand::tracker {

  /// Track finding in each time window of the tracker, from the seeds, with a DAF fit. See the .cpp.
  class tracker_track_finder : public ufw::process {
   public:
    /// The algorithm-specific step: the key `algorithm`
    enum class algorithm_kind {
      road_daf, ///< A road around the seed plus the DAF (road_daf.hpp)
    };

    /// The value of the direction before configure(): neither direction
    static constexpr sand::tracker::kalman::fit_direction s_unset_direction =
        static_cast<sand::tracker::kalman::fit_direction>(-1);

    /// PDG code of the mass hypothesis of the fits: the pion (issue 190). Not a setting: choosing the hypothesis of a
    /// track is the particle identification, a later step that uses the summaries of the fits with each hypothesis
    static constexpr int s_fit_hypothesis = 211;

    tracker_track_finder();
    /// Reads the keys, and builds the global sand::tracker::seeding::seed_builder, so that its errors stop the job here
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// Session and hypothesis, once per job
    void prepare();

    /// Key direction: of the fits, "along" or "against" the motion
    sand::tracker::kalman::fit_direction m_direction{s_unset_direction};
    /// Keys road_sigmas, road_time_tolerance, max_missing_stations, road_passes and road_first_stations
    finding::road_config m_road;
    /// Keys used_weight, min_wires, max_chi2_ndf, max_used_fraction, max_iterations and allow_shared_hits
    finding::finder_config m_finder;
    bool m_prepared{false};               ///< Whether prepare() ran
    sand::tracker::kalman::session m_session;           ///< Propagations, fits and reseeding of the engine
    sand::tracker::kalman::particle_hypothesis m_hyp{}; ///< The hypothesis of the fits, s_fit_hypothesis
    finding::finder_counters m_counters;                ///< Totals of the job, logged at each event
    /// Counters of the reseeding in the job, summed over the calls
    seeding::triplets::build_counters m_reseed_counters;
    std::size_t m_tracks{0}; ///< Tracks of the job
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::tracker_track_finder)
