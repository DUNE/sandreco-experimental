#pragma once

#include <edep_reader/EDEPTrajectory.h>
#include <mc_truth/mc_truth.hpp>
#include <validation/statistics.hpp>

#include <common/utils/settings_checks.h>
#include <tracker/track.h>

#include <cstddef>
#include <optional>
#include <set>
#include <string>
#include <vector>

/**
 * @file association.hpp
 * @brief The association of a track or a seed with a true particle: the owner of the most of its hits, the purity,
 *        the classes matched, clone and fake, and the cut of a reconstructable particle.
 *
 * Library sand_tracker_validation_truth_comparison (src/data/tracker/validation), offered by the global
 * truth_comparison to the validation modules sand::tracker::tracker_validation and sand::tracker::seed_validation; the
 * definitions are those of docs/tracker/validation.md. Checked by the standalone test tracker_validation_library on
 * constructed cases.
 * For validation only: these functions read the Monte Carlo truth (sand_tracker_mc_truth), and no reconstruction
 * component may use them (ctest mc_truth_boundary).
 */

namespace sand::tracker::validation {

  /**
   * @brief The true particle of a track: the owner of the largest number of its hits.
   *
   * The hits of a track are its distinct digits (a digit enters a site twice, once per side, and counts once). A digit
   * counts for its owner only (sand::tracker::mc_truth::digit_truth::owner, the particle that set its TDC), even if it
   * is shared with other particles; a digit without an owner counts in the hits only.
   */
  struct association {
    int particle{mc_truth::no_particle}; ///< Track id of the owner of the most hits; no_particle if no hit has an owner
    std::size_t hits{0};                 ///< Distinct digits of the track
    std::size_t owned{0};                ///< Of them, those owned by particle
    double purity{s_nan};                ///< owned / hits; NaN for a track without hits
    bool matched{false};                 ///< purity >= the threshold of associate()
  };

  /**
   * @brief Associate a track with the true particle that owns the largest number of its hits.
   * @param digits     Positions in the digit collection of the distinct hits of the track (distinct_hits())
   * @param truth      Truth of every digit of the collection (sand::tracker::mc_truth::event_truth::digits)
   * @param min_purity Least purity of a matched track, in (0, 1]
   * @return The particle with the most owned hits; among equal counts the lowest track id. Matched if its purity is at
   *         least min_purity
   * @throws std::out_of_range if a position is not below truth.size()
   */
  association associate(const std::vector<std::size_t>& digits,
                        const std::vector<sand::tracker::mc_truth::digit_truth>& truth, double min_purity);

  /**
   * @brief The distinct hit keys of a track, in the order of their first appearance (sites along the motion).
   * @param t The track
   * @return The values of sand::tracker::track::hit_on_track::hit, each once
   */
  std::vector<std::size_t> distinct_hits(const sand::tracker::track& t);

  /// Class of a track with respect to the true particles of its event
  enum class track_class : int {
    matched = 0, ///< The primary match of its particle
    clone   = 1, ///< Matched to a particle that has a better primary match
    fake    = 2, ///< No particle reaches the purity threshold
  };

  /**
   * @brief Classify the tracks of one event: matched, clone or fake.
   *
   * Among the matched tracks of one particle, the primary match is the one with the highest purity, then the most owned
   * hits, then the first in the collection; the others are clones. A track that is not matched is a fake.
   *
   * @param assoc Association of each track of the event, in the order of the collection
   * @return The class of each track, in the same order
   */
  std::vector<track_class> classify(const std::vector<association>& assoc);

  // The value of a count setting that is not set (common/utils/settings_checks.h)
  using sand::utils::s_unset_count;

  /**
   * @brief Cuts of a reconstructable true particle: the denominator of the efficiency.
   *
   * No defaults: the members start not set (s_unset_count), which fails check(), and come from the keys
   * reconstructable.min_hits and reconstructable.min_stations_with_digits of the validation modules.
   */
  struct reconstructable_cut {
    std::size_t min_hits{s_unset_count}; ///< Least number of digits owned by the particle, >= 1
    /// Least number of tracker stations with a digit owned by the particle, >= 1
    std::size_t min_stations_with_digits{s_unset_count};
  };

  /**
   * @brief The first problem of the cuts: a value below 1 (s_unset_count included). The message names the keys of
   *        the validation modules.
   * @param cut The cuts
   * @return Nothing if the cuts are valid
   */
  std::optional<std::string> check(const reconstructable_cut& cut);

  /**
   * @brief The first problem of the settings that the validation modules have in common, once all their keys are read:
   *        a problem of the cuts (check(const reconstructable_cut&)), an empty output path (not set). The message names
   *        the keys of the modules; the owner adds its name. The least purity of a match is a setting of the global
   *        truth_comparison, checked there.
   * @param cut          Keys reconstructable.min_hits and reconstructable.min_stations_with_digits
   * @param root_path    Key output.root
   * @param summary_path Key output.summary
   * @return Nothing if the settings are valid
   */
  std::optional<std::string> check_common_settings(const reconstructable_cut& cut, const std::string& root_path,
                                                   const std::string& summary_path);

  /**
   * @brief Whether a true particle is reconstructable: charged, with at least cut.min_hits owned digits in at least
   *        cut.min_stations_with_digits stations.
   * @param charge   Charge of the particle [e]
   * @param hits     Digits owned by the particle
   * @param stations_with_digits Stations with a digit owned by the particle
   * @param cut      The cuts
   * @pre cut passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  bool reconstructable(double charge, std::size_t hits, std::size_t stations_with_digits,
                       const reconstructable_cut& cut);

  /**
   * @brief What both validation modules need of a true particle: whether it is a primary, its momentum and polar
   *        angle at production, the stations with its digits, and whether it is reconstructable. Each module adds what
   *        it alone needs in a struct of its own derived from this one.
   */
  struct particle_info {
    const sand::tracker::mc_truth::particle_truth* truth{nullptr}; ///< The particle in the truth of the event
    bool primary{false};            ///< A primary of edep-sim (no parent); false without a trajectory
    double p_production{s_nan};     ///< |p| at production [MeV]; NaN without a trajectory
    double theta_production{s_nan}; ///< Polar angle at production, from +z [rad]; NaN without a trajectory
    /// Stations with a digit of the particle, by their index along z (geoinfo wire_place::station_index)
    std::set<std::size_t> stations_with_digits;
    bool reconstructable{false}; ///< reconstructable() of the particle with the cuts
  };

  /**
   * @brief The particle_info of a true particle.
   * @param truth                The particle in the truth of the event
   * @param trajectory           Its trajectory in the edep-sim tree, or nullptr if the tree has none: then primary is
   *                             false and the production NaN
   * @param stations_with_digits Stations with a digit of the particle (wire_place::station_index of their wires)
   * @param cut                  Cuts of a reconstructable particle
   * @pre cut passes check(): its owner, the module that reads the configuration, checks it there
   */
  particle_info make_particle_info(const sand::tracker::mc_truth::particle_truth& truth,
                                   const EDEPTrajectory* trajectory, std::set<std::size_t> stations_with_digits,
                                   const reconstructable_cut& cut);

} // namespace sand::tracker::validation
