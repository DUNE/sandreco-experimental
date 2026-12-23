#pragma once

#include <common/data.h>
#include <ufw/config.hpp>

#include <map>
#include <mutex>
#include <string>
#include <string_view>

/**
 * @file truth_comparison.hpp
 * @brief Complex data object of the comparison of the tracker chain with the Monte Carlo truth, for a job: the
 *        settings shared by the validation modules and the registry of their output paths. Part of the library
 *        sand_tracker_validation_truth_comparison, with association.hpp, comparison.hpp, statistics.hpp and
 *        output_files.hpp.
 */

namespace sand::tracker::validation {

  class output_claims;

  /**
   * \class sand::tracker::validation::truth_comparison
   *
   * \brief The comparison of the tracker chain with the Monte Carlo truth for a job: the least purity of a match, the
   * same for every validation module, and the output paths in use by their instances.
   *
   * A global, unique complex data object (rule 12 of docs/tracker/architecture.md), configured once in "globals". It
   * offers the library of the validation (association.hpp, comparison.hpp, statistics.hpp, output_files.hpp) to the
   * validation modules sand::tracker::tracker_validation and sand::tracker::seed_validation. For validation only: the
   * library reads the Monte Carlo truth, and no reconstruction component may use it (ctest mc_truth_boundary).
   *
   * \par Output paths
   * The global holds the registry of the output paths of the validation modules: a module claims each of its outputs
   * at configure through an output_claims (output_files.hpp), a path claimed twice by living instances, of the same
   * module or of different ones, throws, and a path is freed when the output_claims that holds it is destroyed. The
   * registry is guarded by a mutex. The modules are destroyed before the globals (the globals are statics of the
   * program), so every claim is freed while the registry exists.
   *
   * \par Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range, and an unknown key throw std::invalid_argument with a message that names the global and the key.
   *
   * | Name         | Type     | Unit | Range  | Description             |
   * |--------------|----------|------|--------|-------------------------|
   * | `min_purity` | `double` |      | (0, 1] | Least purity of a match |
   *
   * Reference values:
   *
   * | Name         | Reference | Justification            |
   * |--------------|-----------|--------------------------|
   * | `min_purity` | 0.5       | Majority of the hits (1) |
   *
   * (1) The particle owns the majority of the hits of the track or of the seed: the usual definition of a match (issue
   * 181, docs/tracker/validation.md).
   *
   * Example:
   * \code{.json}
   * "globals" : {
   *   "sand::tracker::validation::truth_comparison" : { "min_purity" : 0.5 }
   * }
   * \endcode
   */
  class truth_comparison : ufw::data::base<ufw::data::complex_tag, ufw::data::unique_tag, ufw::data::global_tag> {
   public:
    /**
     * @brief Reads the settings.
     * @param cfg The configuration of the global, from "globals"
     * @throws std::invalid_argument on a missing, invalid or unknown key
     */
    explicit truth_comparison(const ufw::config& cfg);

    truth_comparison(const truth_comparison&)             = delete;
    truth_comparison& operator= (const truth_comparison&) = delete;

    /// Least purity of a track or a seed matched to a particle, in (0, 1]: validation::associate()
    double min_purity() const { return m_min_purity; }

   private:
    friend class output_claims;

    double m_min_purity;                       ///< Key min_purity
    std::map<std::string, std::string> m_paths; ///< The output paths claimed (normal paths), with their owner
    std::mutex m_paths_mutex;                  ///< Guards m_paths
  };

  /**
   * @brief Rejects the key min_purity in the configuration of a validation module: it was a key of each module and is
   *        now the one key of the global truth_comparison, so that a job does not set it twice.
   * @param cfg   The configuration of the module
   * @param owner The module, for the message
   * @throws std::invalid_argument if cfg has the key min_purity; the message says where it goes
   */
  void reject_moved_min_purity(const ufw::config& cfg, std::string_view owner);

} // namespace sand::tracker::validation

UFW_DECLARE_COMPLEX_DATA(sand::tracker::validation::truth_comparison);
