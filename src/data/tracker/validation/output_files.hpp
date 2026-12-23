#pragma once

#include <ufw/config.hpp>

#include <string>
#include <string_view>
#include <vector>

class TFile;

/**
 * @file output_files.hpp
 * @brief The output files of the validation modules: the claims of the paths in the registry of the global
 *        sand::tracker::validation::truth_comparison, made at configuration, the JSON of a summary, and the report of a
 *        failure to write at the end of the job.
 *
 * Library sand_tracker_validation_truth_comparison (src/data/tracker/validation), offered by the global
 * truth_comparison to the validation modules sand::tracker::tracker_validation and sand::tracker::seed_validation.
 * One registry for both modules: two instances, of the same module or of different ones, cannot write the same file.
 * Checked by the standalone test tracker_validation_library on constructed cases.
 */

namespace sand::tracker::validation {

  class truth_comparison;

  /**
   * @brief Absolute normal form of a path, to compare two spellings of the same file.
   * @param owner The module that names the path, for the message
   * @param path  The path, absolute or relative to the working directory
   * @return std::filesystem::weakly_canonical of the absolute path
   * @throws std::invalid_argument if the path cannot be made absolute and normal, naming owner and path
   */
  std::string normal_path(std::string_view owner, const std::string& path);

  /**
   * @brief The output paths claimed by one instance of a validation module, held in the registry of the global
   *        truth_comparison until the object is destroyed.
   *
   * A module keeps one as a member and claims each of its outputs at configure: a second claim of the same file (by
   * normal_path()) in the same registry, by any living instance of any validation module, throws. The destructor frees
   * the paths, so that a later instance may write them again; the registry must outlive the object, as the globals
   * outlive the modules. Thread-safe: the registry is guarded by its mutex.
   */
  class output_claims {
   public:
    output_claims()                                 = default;
    output_claims(const output_claims&)             = delete;
    output_claims& operator= (const output_claims&) = delete;
    /// Frees the paths claimed by this object
    ~output_claims();

    /**
     * @brief Claims a path for this object.
     * @param registry The global that holds the registry; every claim of an object goes to the same registry
     * @param owner    The module that writes the path (its name), kept in the registry for the message of a later claim
     * @param path     The output path
     * @throws std::invalid_argument if the path is invalid (normal_path()) or already claimed by a living object, this
     *         one included; the message names the owner of the path
     * @throws std::logic_error if an earlier claim of this object went to another registry
     */
    void claim(truth_comparison& registry, std::string_view owner, const std::string& path);

   private:
    truth_comparison* m_registry{nullptr}; ///< The registry of the claims, not owned; null before the first claim
    std::vector<std::string> m_keys;       ///< The normal paths claimed, freed by the destructor
  };

  /**
   * @brief NaN and infinite numbers as null, in place, in a JSON tree: JSON has no NaN.
   * @param j The tree
   */
  void nan_to_null(ufw::json& j);

  /**
   * @brief Logs a failure to write an output at the end of the job as an error, without throwing: it runs in a
   *        destructor.
   * @param owner  The module, for the message
   * @param what   What could not be written ("summary", "ROOT file")
   * @param path   The output path
   * @param reason Why
   */
  void log_write_failure(std::string_view owner, std::string_view what, const std::string& path,
                         std::string_view reason) noexcept;

  /**
   * @brief Writes and closes the ROOT file of a validation module at the end of the job, without throwing: a write
   *        error of ROOT or an exception is logged (log_write_failure()).
   * @param owner The module, for the message
   * @param file  The file, open
   * @param path  Its path, for the message
   */
  void close_root_file(std::string_view owner, TFile& file, const std::string& path) noexcept;

} // namespace sand::tracker::validation
