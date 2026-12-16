#pragma once

#include <kalman/daf.hpp>
#include <kalman/measurement.hpp>
#include <kalman/session.hpp>
#include <kalman/state.hpp>
#include <kalman/track.hpp>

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
 * windows, the seeds and sand::geoinfo, and checked by the standalone test tracker_track_finder on constructed wires.
 * Nothing here reads sand::geoinfo or the Monte Carlo truth. See docs/tracker/pattern_recognition.md, section "Track
 * finding".
 */

namespace sand::tracker::finding {

  /// A wire plane of the tracker: one view of one station, at constant z
  struct plane {
    double z;            ///< Plane [mm]
    std::size_t station; ///< Position of its station in the stations ordered by z
  };

  /// One hit of a time window, as the track finder sees it
  struct finder_hit {
    std::size_t hit;                           ///< Position of the hit in the `tracker_hits` store
    sand::tracker::kalman::wire_geometry wire; ///< Its wire
    double max_radius;                         ///< Maximum drift radius of the cell [mm]
    double tdc;                                ///< TDC [ns]
    double earliest;                           ///< Start of the crossing-time interval of the hit [ns]
    double latest;                             ///< End of the crossing-time interval of the hit [ns]
    std::size_t plane;                         ///< Position of the plane of its wire in the planes ordered by z
    std::size_t wire_id;                       ///< Identifier of its wire: hits with the same identifier share it
  };

  /// The hits of one time window
  struct window_hits {
    std::vector<finder_hit> hits; ///< The hits, in the order of the window (by time)

    /// Position in hits of the hit at a position of the store, or nullopt if the hit is not in the window
    std::optional<std::size_t> find(std::size_t store_position) const;

    /// Add a hit (its store position must not be in the window already)
    void add(const finder_hit& h);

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
   */
  using algorithm_step =
      std::function<std::optional<candidate>(const sand::tracker::seed&, const window_hits&,
                                             const std::vector<bool>& available, sand::tracker::kalman::session&)>;

  /**
   * @brief The reseeding: new seeds from the free hits of the window, given by their positions in the store, in the
   *        order of the window. The module calls the global sand::tracker::seeding::seed_builder, as the seed finder.
   */
  using reseeder = std::function<std::vector<sand::tracker::seed>(const std::vector<std::size_t>& free_hits)>;

  /// The value of a floating setting that is not set: quiet NaN, which fails every check of a range
  inline constexpr double s_nan = std::numeric_limits<double>::quiet_NaN();
  /// The value of an int setting that is not set: -1, below the range of each (>= 0 or >= 1)
  inline constexpr int s_unset_int = -1;
  /// The value of a count setting that is not set: 0, below the range of each (>= 7)
  inline constexpr std::size_t s_unset_count = 0;

  /**
   * @brief Settings of the common part of the track finder (keys of sand::tracker::tracker_track_finder).
   *
   * No defaults: every member starts not set (NaN, s_unset_int or s_unset_count; allow_shared_hits has no initializer),
   * which fails check(), and comes from a key of the configuration of the module.
   */
  struct finder_config {
    double used_weight{s_nan}; ///< A hit is assigned to a track if its weight (assigned_hits()) is above it, in [0, 1)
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

  /**
   * @brief The order in which the seeds of a window are tried: the best first.
   *
   * By chi2 / ndf of kalman::seed_quality() (the chi2 and ndf of the seed), increasing; equal values by ndf,
   * decreasing (more hits first); then by the keys of their hits, lexicographically; then by position. A seed with a
   * chi2 / ndf that is not a number (or ndf < 1) comes after all the others. The order depends on the seeds only, not
   * on their order in the input, but for identical seeds.
   *
   * @param seeds The seeds
   * @return Positions in seeds, in the order to try them
   */
  std::vector<std::size_t> order_seeds(const std::vector<sand::tracker::seed>& seeds);

  /**
   * @brief Fraction of the hits of a seed already used by accepted tracks.
   * @param s    The seed
   * @param hits The hits of its window
   * @param used Flag of each hit of the window: used by an accepted track
   * @return used hits / hits; 0 for a seed without hits
   * @throws std::invalid_argument if a hit of the seed is not in the window
   */
  double used_fraction(const sand::tracker::seed& s, const window_hits& hits, const std::vector<bool>& used);

  /**
   * @brief The hits assigned to a fitted track: those whose weight is above used_weight.
   *
   * The weight of a hit is the sum of the DAF weights of its candidates (its two sides): the probability that the hit
   * belongs to the track, whichever side. The weight of the best side alone would split that probability for a hit
   * close to its wire, where the two sides cannot be told apart (2 |d| / v_d below the time resolution: |d| < 0.2 mm
   * here), and leave such a hit out of the track although it surely belongs to it.
   * @param trk         The track, with a fit result (one weight per candidate)
   * @param used_weight Threshold
   * @return Store positions of the assigned hits (the ids of the candidates), increasing
   * @throws std::invalid_argument if the fit result does not have one weight per candidate
   */
  std::vector<std::size_t> assigned_hits(const sand::tracker::kalman::track& trk, double used_weight);

  /**
   * @brief Number of distinct wires of a set of hits.
   * @param hits      The hits of the window
   * @param positions Store positions of hits of the window
   * @throws std::invalid_argument if a position is not a hit of the window
   */
  std::size_t distinct_wires(const window_hits& hits, const std::vector<std::size_t>& positions);

  /// Why a candidate was not accepted (or that it was)
  enum class verdict {
    accepted,   ///< Accepted
    fit_failed, ///< The DAF outcome (of the fit or of the refit) is not ok
    few_wires,  ///< Fewer than min_wires wires with a hit of weight above used_weight
    bad_chi2,   ///< chi2 / ndf above max_chi2_ndf, or ndf not positive
  };

  /**
   * @brief Acceptance of a fitted candidate: the outcome is ok, at least min_wires distinct wires are assigned
   *        (assigned_hits()), and chi2 / ndf of the fit is at most max_chi2_ndf (with ndf > 0).
   */
  verdict judge(const candidate& c, const window_hits& hits, const finder_config& cfg);

  /**
   * @brief The candidate reduced to its assigned hits and fitted again: the track that the finder outputs.
   *
   * The sites keep the candidates (both sides) of the assigned hits only; sites left empty are removed. The refit
   * uses the same prior, direction and hypothesis, and as initial weights those of the first fit on the kept
   * candidates (kalman::track::initial_weights), so that it starts from the solution of the first fit.
   *
   * @param c           A candidate with an ok outcome
   * @param used_weight Threshold of assigned_hits()
   * @param kfs         Session of the fit
   * @return The refitted candidate (its outcome may be a failure); nothing if fewer than 7 sites are left (6
   *         parameters: no degree of freedom)
   */
  std::optional<candidate> prune_and_refit(const candidate& c, double used_weight, sand::tracker::kalman::session& kfs);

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
   * 1. The seeds are tried in the order of order_seeds(). A seed with more than max_used_fraction of its hits used
   *    by accepted tracks is skipped. Otherwise the algorithm step runs with the free hits of the window (with
   *    allow_shared_hits, with all of them).
   * 2. A candidate with an ok outcome is reduced to its assigned hits and refitted (prune_and_refit()); the refit is
   *    accepted if judge() says so. The hits of an accepted track are marked used.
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
