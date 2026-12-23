#pragma once

#include <kalman/daf.hpp>
#include <kalman/measurement.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>
#include <kalman_bridge/kalman_wire.hpp>

#include <common/utils/settings_checks.h>
#include <tracker/seed.h>

#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

/**
 * @file finding.hpp
 * @brief The common part of the track finder of the tracker, on plain inputs: the hits of a window, the order of the
 *        seeds, the bookkeeping of the used hits, the acceptance of a candidate track and the iteration with new
 *        seeds on the free hits (find_tracks()).
 *
 * The algorithm-specific step, which turns a seed into a candidate track, is a function given to find_tracks()
 * (algorithm_step): the road around the seed plus the DAF of road_daf.hpp today, the combinatorial Kalman filter of
 * issue 18b later. Used by the module sand::tracker::tracker_track_finder, which fills the inputs from the hits, the
 * windows, the seeds and sand::geoinfo, and checked by the standalone test tracker_finding on constructed wires.
 * Nothing here reads sand::geoinfo (the planes of the road are given by the caller, road_daf.hpp) or the Monte Carlo
 * truth. See docs/tracker/pattern_recognition.md, section "Track finding".
 */

namespace sand::tracker::finding {

  /// The hits of one time window: kalman::located_hit, whose place.plane_along_z is the position of the plane of the
  /// wire in the planes ordered by z (sand::geoinfo::tracker_info::get_plane_by_z_order()) and place.wire_index the
  /// identifier of the wire (hits with the same identifier share it)
  struct window_hits {
    std::vector<sand::tracker::kalman::located_hit> hits; ///< The hits, in the order of the window (by time)

    /// Position in hits of the hit at a position of the store, or nullopt if the hit is not in the window
    std::optional<std::size_t> find(std::size_t store_position) const;

    /// Add a hit (its store position must not be in the window already)
    void add(const sand::tracker::kalman::located_hit& h);

   private:
    std::unordered_map<std::size_t, std::size_t> m_by_store; ///< Store position -> position in hits
  };

  /// A candidate track of the algorithm-specific step
  struct candidate {
    sand::tracker::kalman::track track;             ///< Sites and candidates, and the result of the fit
    sand::tracker::kalman::daf_outcome outcome;     ///< Outcome of the fit
    sand::tracker::kalman::state prior;             ///< Prior of the fit (the seed), used again by the refit
    sand::tracker::kalman::fit_direction direction; ///< Direction of the fit, the order of track.sites
  };

  /**
   * @brief The algorithm-specific step: one seed, the hits of its window with the ones it may use, the session.
   *
   * Returns a candidate (the Kalman track and the outcome of its fit), or nothing if the algorithm finds no track to
   * fit. It may use only the hits whose flag in `available` is true (the free hits, or every hit of the window with
   * allow_shared_hits).
   *
   * The extension point of the track finding: road_daf() (road_daf.hpp) is the step of today, and the combinatorial
   * Kalman filter of issue 18b will be a second step given to find_tracks(), chosen by the key `algorithm` of the
   * module, with the same common part (seed order, used hits, acceptance, reseeding).
   */
  using algorithm_step =
      std::function<std::optional<candidate>(const sand::tracker::seed&, const window_hits&,
                                             const std::vector<bool>& available, sand::tracker::kalman::session&)>;

  /**
   * @brief The reseeding: new seeds from the free hits of the window, given by their positions in the store, in the
   *        order of the window. The module calls the global sand::tracker::seeding::seed_builder, as the seed finder.
   */
  using reseeder = std::function<std::vector<sand::tracker::seed>(const std::vector<std::size_t>& free_hits)>;

  // The values of a setting that is not set (common/utils/settings_checks.h)
  using sand::utils::s_nan;
  using sand::utils::s_unset_count;
  using sand::utils::s_unset_int;

  /**
   * @brief Settings of the common part of the track finder (keys of sand::tracker::tracker_track_finder).
   *
   * No defaults: every member starts not set (NaN, s_unset_int or s_unset_count; allow_shared_hits has no initializer),
   * which fails check(), and comes from a key of the configuration of the module.
   */
  struct finder_config {
    double used_weight{s_nan}; ///< A hit is assigned to a track if its weight (find_tracks()) is above it, in [0, 1)
    std::size_t min_wires{s_unset_count}; ///< Least number of assigned wires of an accepted track, >= 7
    double max_chi2_ndf{s_nan};           ///< Largest chi2 / ndf of the fit of an accepted track, > 0
    double max_used_fraction{s_nan}; ///< A seed with more than this fraction of its hits used is skipped, in [0, 1]
    int max_iterations{s_unset_int}; ///< Passes over the seeds, the first with the input seeds, >= 1 (1: no reseeding)
    bool allow_shared_hits;          ///< Whether the used hits stay available to later candidates
  };

  /**
   * @brief The first problem of a finder configuration: a value out of its range, NaN and the values of the settings
   *        not set included. The message names the keys of sand::tracker::tracker_track_finder.
   * @return Nothing if the configuration is valid
   */
  std::optional<std::string> check(const finder_config& cfg);

  /// Counters of find_tracks(), for the log and the studies
  struct finder_counters {
    std::size_t seeds{0};               ///< Seeds considered, all iterations
    std::size_t skipped_used{0};        ///< Seeds skipped for their used hits
    std::size_t no_candidate{0};        ///< Seeds for which the step found no track to fit
    std::size_t fit_failed{0};          ///< Candidates whose fit or refit failed
    std::size_t few_wires{0};           ///< Candidates with too few assigned wires
    std::size_t bad_chi2{0};            ///< Candidates with chi2 / ndf above the cut
    std::vector<std::size_t> accepted;  ///< Tracks accepted in each iteration, summed over the calls
    std::vector<std::size_t> new_seeds; ///< Seeds of each iteration (the input seeds first), summed over the calls
  };

  /// An accepted track: the refitted candidate and the iteration that found it
  struct accepted_track {
    candidate track;       ///< The track, refitted on its assigned hits
    std::size_t iteration; ///< Iteration, from 0 (the input seeds); for the log only, not stored in the output
  };

  /**
   * @brief Find the tracks of one time window.
   *
   * 1. The seeds are tried in order, the best first: by chi2 / ndf of seeding::seed_quality() (the chi2 and ndf of
   *    the seed), increasing; equal values by ndf, decreasing (more hits first); then by the keys of their hits,
   *    lexicographically; then by position. A seed with a chi2 / ndf that is not a number (or ndf < 1) comes after all
   *    the others. The order depends on the seeds only, not on their order in the input, but for identical seeds. A
   *    seed with more than max_used_fraction of its hits used by accepted tracks is skipped (a seed without hits has
   *    none used). Otherwise the algorithm step runs with the free hits of the window (with
   *    allow_shared_hits, with all of them).
   * 2. A candidate with an ok outcome is reduced to its assigned hits and refitted. A hit is assigned if its weight,
   *    the sum of the DAF weights of its candidates (its two sides), is above used_weight: the probability that the
   *    hit belongs to the track, whichever side (the best side alone would split that probability for a hit close to
   *    its wire, where the two sides cannot be told apart, and leave it out). The refit keeps the candidates of the
   *    assigned hits (sites left empty are removed) and starts from the weights of the first fit, with the same prior,
   *    direction and hypothesis; with fewer than 7 sites left there is no refit, counted as few_wires. The refit is
   *    accepted if its outcome is ok, at least min_wires distinct wires are assigned, and chi2 / ndf is at most
   *    max_chi2_ndf with ndf > 0 (otherwise counted as fit_failed, few_wires or bad_chi2). The hits of an accepted
   *    track are marked used.
   * 3. After all the seeds, new seeds are built on the free hits (reseed) and tried in the same way, up to
   *    max_iterations passes in all. An iteration that accepts no track ends the search: the free hits are then those
   *    of the previous reseeding, which would give the same seeds again.
   *
   * @param seeds The seeds of the window
   * @param hits  The hits of the window
   * @param step  The algorithm-specific step
   * @param reseed The reseeding; not called with max_iterations 1
   * @param kfs   Session, given to the step and used by the refit
   * @param cfg   Settings
   * @param counters Counters, incremented
   * @return The accepted tracks, in the order of acceptance
   * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
   * @throws std::invalid_argument if a hit of a seed is not in the window
   */
  std::vector<accepted_track> find_tracks(const std::vector<sand::tracker::seed>& seeds, const window_hits& hits,
                                          const algorithm_step& step, const reseeder& reseed,
                                          sand::tracker::kalman::session& kfs, const finder_config& cfg,
                                          finder_counters& counters);

} // namespace sand::tracker::finding
