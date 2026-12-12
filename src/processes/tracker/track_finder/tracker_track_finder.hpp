#pragma once

#include "finding.hpp"
#include "road_daf.hpp"

#include "../seed_finder/seed_pipeline.hpp"

#include <geoinfo/tracker_info.hpp>
#include <kalman/particle.hpp>
#include <kalman/session.hpp>
#include <kalman/track.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <ufw/process.hpp>

#include <cstddef>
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

    /// PDG code of the mass hypothesis of the fits: the pion (issue 190). Not a setting: choosing the hypothesis of a
    /// track is the particle identification, a later step that uses the summaries of the fits with each hypothesis
    static constexpr int s_fit_hypothesis = 211;

    /**
     * @brief Settings of the track finder, from the configuration (see the .cpp for the keys).
     *
     * Every value here is the default of a configuration key; the comment of each says where it comes from (also in
     * docs/tracker/pattern_recognition.md, section "Track finding").
     */
    struct settings {
      /// algorithm = road_daf: the only algorithm until the combinatorial Kalman filter (issue 18b)
      algorithm_kind algorithm{algorithm_kind::road_daf};
      /// direction = along: the fit along the motion; choosing the direction from the hits for the tracks that stop
      /// in the tracker is step 20
      sand::tracker::kalman::fit_direction direction{sand::tracker::kalman::fit_direction::along_motion};
      /// road_sigmas = 3: the 99.73% quantile (3 sigma) of the position predicted across the wire, a Gaussian of one
      /// degree of freedom (2 changes the efficiency by 0.2 points, issue 190). road_time_tolerance = 10 ns: about 3
      /// sigma of the 3.5 ns time resolution, the margin of the spill slicer (issue 188) and the window tolerance of
      /// the seeds. max_missing_stations = 2: hand-chosen (every station has three views, so a particle that crosses
      /// it leaves hits there unless a dead time hides them); 3 changes the efficiency by 0.3 points (issue 190).
      /// road_passes = 2: one short road from the seed and one over the whole tracker from its fit, the least that
      /// road_first_stations allows; 3 changes 1 primary of 1124 (issue 190). road_first_stations = 4: the seed
      /// station and 3 on each side, a lever arm of about 7 stations, where the sagitta of a 1 GeV/c track in 0.6 T
      /// (about 5 mm over 0.5 m) measures q/p to some 10%; the highest efficiency of the scan of issue 190 (2 to 10
      /// stations; 0, the whole tracker from the seed, 11 points less: the q/p of a seed is known to about 100%),
      /// 6 gives fewer clones for 0.3 points less efficiency
      finding::road_config road{3., 10., 2, 2, 4};
      /// used_weight = 0.5: the weight of a hit (the sum of the DAF weights of its two sides) is the probability that
      /// it belongs to the track; above 0.5 it is more likely on the track than not
      double used_weight{0.5};
      /// min_wires = 7: 6 parameters + 1, the least number for ndf >= 1 (also the lower bound of the key), as for the
      /// seeds
      std::size_t min_wires{7};
      /// max_chi2_ndf = 5: hand-chosen, to be tuned with the validation: above the 99.73% quantile of chi2 / ndf at
      /// the smallest ndf (3.0 at ndf = 7), with room for the pion hypothesis on other particles; the scale of the
      /// cut of the seeds (issue 189)
      double max_chi2_ndf{5.};
      /// max_used_fraction = 0.5: hand-chosen, to be tuned with the validation: a seed of an accepted track has all
      /// its hits used, a seed of a neighbour shares a group of adjacent wires (3 of its 9 wires)
      double max_used_fraction{0.5};
      /// max_iterations = 2: one reseeding on the free hits, 3 points of efficiency in single interactions; a third
      /// pass finds 1 more primary of 1124 (issue 190)
      int max_iterations{2};
      /// allow_shared_hits = false: a hit belongs to one track; true gives more clones and fakes and no more efficiency
      /// (issue 190)
      bool allow_shared_hits{false};
      /// seeding: the settings of the reseeding, read by seeding::parse_settings() as those of the seed finder; they
      /// must match the configuration of sand::tracker::seed_finder (ufw has no shared configuration blocks)
      seeding::pipeline_settings seeding{};
    };

    tracker_track_finder();
    void configure(const ufw::config& cfg) override;
    void run() override;

    /// The settings, as configured
    const settings& configuration() const { return m_settings; }

   private:
    /// Stations, planes, session, probe and hypothesis, once per job
    void prepare();

    settings m_settings;                  ///< The configuration
    bool m_prepared{false};               ///< Whether prepare() ran
    seeding::station_layout m_layout;     ///< Stations and views of the tracker, by z, for the reseeding
    std::vector<finding::plane> m_planes; ///< Wire planes ordered by z
    std::unordered_map<const sand::geoinfo::tracker_info::wire*, std::size_t> m_plane_of; ///< Plane of each wire
    sand::field_probe m_probe;                          ///< Field lookup, for the reseeding
    sand::tracker::kalman::session m_session;           ///< Propagations and fits of the engine
    sand::tracker::kalman::particle_hypothesis m_hyp{}; ///< The hypothesis of the fits, s_fit_hypothesis
    finding::finder_counters m_counters;                ///< Totals of the job, logged at each event
    std::size_t m_tracks{0};                            ///< Tracks of the job
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::tracker_track_finder)
