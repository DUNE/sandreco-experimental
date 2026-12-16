#pragma once

#include "finding.hpp"
#include "road_daf.hpp"

#include <geoinfo/tracker_info.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/track.hpp>
#include <seeding/triplet_seeding.hpp>

#include <ufw/process.hpp>

#include <cstddef>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace sand::tracker {

  /// Track finding in each time window of the tracker, from the seeds, with a DAF fit. See the .cpp.
  class tracker_track_finder : public ufw::process {
   public:
    /// The algorithm-specific step: the key `algorithm`
    enum class algorithm_kind {
      road_daf, ///< A road around the seed plus the DAF (road_daf.hpp)
    };

    /// The value of settings::algorithm that is not set: no algorithm, which fails check()
    static constexpr algorithm_kind s_unset_algorithm = static_cast<algorithm_kind>(-1);
    /// The value of settings::direction that is not set: neither direction, which fails check()
    static constexpr sand::tracker::kalman::fit_direction s_unset_direction =
        static_cast<sand::tracker::kalman::fit_direction>(-1);

    /// PDG code of the mass hypothesis of the fits: the pion (issue 190). Not a setting: choosing the hypothesis of a
    /// track is the particle identification, a later step that uses the summaries of the fits with each hypothesis
    static constexpr int s_fit_hypothesis = 211;

    /**
     * @brief Settings of the track finder, from the configuration (see the .cpp for the keys).
     *
     * No defaults: every member comes from a key of the configuration, and starts not set (NaN, s_unset_algorithm,
     * s_unset_direction, finding::s_unset_int or finding::s_unset_count; allow_shared_hits has no initializer), which
     * fails check(). The reference value of each key, its unit and its justification are in the Configuration section
     * of the module (the .cpp).
     */
    struct settings {
      algorithm_kind algorithm{s_unset_algorithm}; ///< Key algorithm: the algorithm-specific step
      /// Key direction: of the fits, "along" or "against" the motion
      sand::tracker::kalman::fit_direction direction{s_unset_direction};
      /// Keys road_sigmas, road_time_tolerance, max_missing_stations, road_passes and road_first_stations
      finding::road_config road;
      double used_weight{finding::s_nan};            ///< Key used_weight: least weight of an assigned hit, in [0, 1)
      std::size_t min_wires{finding::s_unset_count}; ///< Key min_wires: least number of assigned wires, >= 7
      double max_chi2_ndf{finding::s_nan};           ///< Key max_chi2_ndf: largest chi2 / ndf of an accepted track, > 0
      /// Key max_used_fraction: largest fraction of used hits of a seed tried, in [0, 1]
      double max_used_fraction{finding::s_nan};
      int max_iterations{finding::s_unset_int}; ///< Key max_iterations: passes over the seeds (1: no reseeding), >= 1
      bool allow_shared_hits; ///< Key allow_shared_hits: whether a used hit stays available to later candidates
    };

    /// The settings of the common part of the finder (finding::find_tracks()) in s
    static finding::finder_config finder(const settings& s);

    /**
     * @brief The first problem of the settings: an algorithm or a direction not set, or a problem of the road
     *        (finding::check(const finding::road_config&)) or of the common part (finding::check(const
     *        finding::finder_config&)). The message names the keys of the module.
     * @return Nothing if the settings are valid
     */
    static std::optional<std::string> check(const settings& s);

    tracker_track_finder();
    /// Reads the keys, and builds the global sand::tracker::seeding::seed_builder, so that its errors stop the job here
    void configure(const ufw::config& cfg) override;
    void run() override;

    /// The settings, as configured
    const settings& configuration() const { return m_settings; }

   private:
    /// Planes, session and hypothesis, once per job
    void prepare();

    settings m_settings;                  ///< The configuration
    bool m_prepared{false};               ///< Whether prepare() ran
    std::vector<finding::plane> m_planes; ///< Wire planes ordered by z
    std::unordered_map<const sand::geoinfo::tracker_info::wire*, std::size_t> m_plane_of; ///< Plane of each wire
    sand::tracker::kalman::session m_session;           ///< Propagations, fits and reseeding of the engine
    sand::tracker::kalman::particle_hypothesis m_hyp{}; ///< The hypothesis of the fits, s_fit_hypothesis
    finding::finder_counters m_counters;                ///< Totals of the job, logged at each event
    seeding::build_counters m_reseed_counters;          ///< Counters of the reseeding in the job, summed over the calls
    std::size_t m_tracks{0};                            ///< Tracks of the job
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::tracker_track_finder)
