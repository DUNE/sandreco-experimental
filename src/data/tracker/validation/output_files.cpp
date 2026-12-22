#include <validation/output_files.hpp>

#include <TFile.h>

#include <ufw/utils.hpp>

#include <cmath>
#include <exception>
#include <filesystem>
#include <map>
#include <mutex>
#include <stdexcept>

namespace sand::tracker::validation {

  namespace {

    /// The output paths held by the living output_claims of the program (normal paths), with their owner
    std::map<std::string, std::string>& paths_in_use() {
      static std::map<std::string, std::string> paths;
      return paths;
    }

    /// Guards paths_in_use()
    std::mutex& paths_mutex() {
      static std::mutex m;
      return m;
    }

  } // namespace

  std::string normal_path(std::string_view owner, const std::string& path) {
    try {
      return std::filesystem::weakly_canonical(std::filesystem::absolute(path)).string();
    } catch (const std::filesystem::filesystem_error& e) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: invalid output path '{}': {}", owner, path, e.what()));
    }
  }

  output_claims::~output_claims() {
    std::lock_guard<std::mutex> const lock(paths_mutex());
    for (auto const& key : m_keys) {
      paths_in_use().erase(key);
    }
  }

  void output_claims::claim(std::string_view owner, const std::string& path) {
    auto const key = normal_path(owner, path);
    std::lock_guard<std::mutex> const lock(paths_mutex());
    auto const [it, inserted] = paths_in_use().emplace(key, std::string(owner));
    if (!inserted) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: the output file '{}' is already written by this or another instance of {}; give each "
                             "instance its own output.root and output.summary.",
                             owner, path, it->second));
    }
    m_keys.push_back(key);
  }

  void nan_to_null(ufw::json& j) {
    if (j.is_object() || j.is_array()) {
      for (auto& x : j) {
        nan_to_null(x);
      }
    } else if (j.is_number_float() && !std::isfinite(j.get<double>())) {
      j = nullptr;
    }
  }

  void log_write_failure(std::string_view owner, std::string_view what, const std::string& path,
                         std::string_view reason) noexcept {
    try {
      UFW_ERROR("{}: the {} '{}' could not be written: {}", owner, what, path, reason);
    } catch (...) {
      // UFW_ERROR logs, then throws: the log is what is wanted
    }
  }

  void close_root_file(std::string_view owner, TFile& file, const std::string& path) noexcept {
    try {
      file.Write(nullptr, TObject::kOverwrite);
      bool failed = file.TestBit(TFile::kWriteError);
      file.Close();
      failed = failed || file.TestBit(TFile::kWriteError);
      if (failed) {
        log_write_failure(owner, "ROOT file", path, "ROOT reported a write error");
      }
    } catch (const std::exception& e) {
      log_write_failure(owner, "ROOT file", path, e.what());
    } catch (...) {
      log_write_failure(owner, "ROOT file", path, "unknown exception");
    }
  }

} // namespace sand::tracker::validation
