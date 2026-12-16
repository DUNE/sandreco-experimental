#include <tracker_validation.hpp>

#include <edep_reader/edep_reader.hpp>
#include <genie_reader/genie_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/track_conversion.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <TDirectory.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGeoNavigator.h>
#include <TGeoNode.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TTree.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_validation
   *
   * \brief Validation of a collection of tracks against the Monte Carlo truth, into a ROOT file and a JSON summary.
   *
   * It associates the tracks with the true particles and measures the efficiency, purity, clones and fakes, the fit at
   * the start of the track, the hypothesis summaries and the electrons. It writes a ROOT file with histograms and two
   * ntuples, and a JSON summary of the main numbers.
   *
   * A validation module, not a reconstruction step: it reads the Monte Carlo truth, which does not exist on real data.
   * It is on the allow-list of sand_tracker_mc_truth (ALLOWED in tests/code_rules/check_mc_truth_boundary.py). The
   * input is any sand::tracker::tracks collection, chosen with the requirement `tracks`: the tracks of
   * sand::tracker::tracker_ideal_tracks today, those of the track finder or of the final fit later. The definitions of
   * every metric are in docs/tracker/validation.md; in brief:
   *
   * - **Truth.** sand::tracker::mc_truth::make_event_truth() on the digits: each digit belongs to its owner, the
   *   particle that set its TDC, even if other particles contributed to it.
   * - **Association.** Each track goes to the particle that owns the largest number of its hits (its distinct digits;
   *   the lowest track id among equal counts); the purity is that fraction. A track is matched if its purity is at
   *   least `min_purity`; among the matched tracks of one particle the one with the highest purity, then the most owned
   *   hits, then the first in the collection, is the primary match, the others are clones. A track that is not
   *   matched is a fake (sand::tracker::validation::associate(), classify()).
   * - **Reconstructable.** A charged particle of the truth with at least `reconstructable.min_hits` owned digits in at
   *   least `reconstructable.min_stations_with_digits` stations with digits (tracker stations where it owns at least
   *   one digit, not every station it crosses): the denominator of the efficiency. The efficiency is the
   *   fraction of them with a primary match.
   * - **Start of the track.** Its first site along the motion, sites.front(). The true state there is the state of the
   *   particle on the plane of the site from the first digit of the site that it owns
   *   (sand::tracker::mc_truth::particle_truth::digit_states); if it owns none, its crossing of the plane closest in
   *   time to the fitted time (the true time of the first digit of the site for a track not fitted).
   * - **Fit quality**, for the primary matches with a fit (status other than not_fitted): success rate, dp/p, the
   *   residuals (fit - true) of x, y, tx, ty, q/p and t at the start of the track and their pulls with the stored
   *   covariance, chi2/ndf, and the
   *   fraction of the digits of the particle whose candidate with the larger DAF weight is on the true side. In the
   *   summary: core mean and sigma (mean and rms iterated 10 times within 3 rms, as in the studies of
   *   docs/kalman/validation.md), median and half width 16-84% (quantiles linearly interpolated), and the tails:
   *   the fraction of |dp/p - core mean| beyond 3 core sigma, of |pull| beyond 3.
   * - **Hypothesis summaries.** For each one: status, chi2/ndf, and dp/p and the q/p pull at the start of the track.
   * - **Electrons.** Efficiency of e±, fraction of their tracks not fitted with the reasons, and dp/p in bins of the
   *   true fraction of energy radiated in the tracker: the photon daughters of at least `electrons.photon_threshold`
   *   emitted between the first and the last digit of the particle (photon_fraction, complete above the gamma
   *   threshold of edep-sim, 10 MeV), and the fraction of energy lost between them from the true momentum, ionisation
   *   included (loss_fraction).
   * - **Per true particle.** The stations with digits, how it ends, and the vertex of its interaction: from
   *   sand::genie_reader if `genie` is true (EvtVtx and the target nucleus), otherwise the first point of its primary
   *   ancestor; the kind of volume of the vertex (sand::tracker::mc_truth::end_volume_kind()) and, in a target, its
   *   material.
   *
   * \subsection Output
   * The ROOT file `output.root` holds:
   * - the ntuple `tracks`, one row per track (sand::tracker::tracker_validation::track_row), and the ntuple
   *   `particles`, one row per reconstructable particle (sand::tracker::tracker_validation::particle_row);
   * - the efficiencies (TEfficiency) `efficiency_p` and `efficiency_theta` versus the momentum and polar angle at
   *   production, and the rates per track `fake_rate_p`, `clone_rate_p` versus the true momentum at the start of the
   *   track of the associated particle;
   * - the histograms `purity`, `dp_over_p`, `pull_x`, `pull_y`, `pull_tx`, `pull_ty`, `pull_qop`, `pull_t`, `chi2_ndf`,
   *   `dp_over_p_vs_p` of the fitted primary matches, and for e± `electron_photon_fraction`,
   *   `electron_loss_fraction` (reconstructable e±), `electron_dp_over_p_vs_photon_fraction` and
   *   `electron_dp_over_p_vs_loss_fraction` (fitted primary matches).
   *
   * The JSON summary `output.summary` holds the main numbers of the job (one sample); the script
   * src/processes/tracker/validation/validation_summary.py compares two summaries or prints a table of several. Both
   * files are written at the end of the job.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are those
   * of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                                       | Type            | Unit     | Range     | Description              |
   * |--------------------------------------------|-----------------|----------|-----------|--------------------------|
   * | `min_purity`                               | `double`        |          | (0, 1]    | Least purity of a match  |
   * | `reconstructable.min_hits`                 | `int`           | digits   | >= 1      | Least owned digits       |
   * | `reconstructable.min_stations_with_digits` | `int`           | stations | >= 1      | Least stations hit       |
   * | `electrons.photon_threshold`               | `double`        | MeV      | >= 0      | Least photon energy      |
   * | `genie`                                    | `bool`          |          |           | Vertex from genie_reader |
   * | `label`                                    | `string`        |          |           | Name of the sample       |
   * | `output.root`                              | `string`        |          | nonempty  | ROOT file, recreated     |
   * | `output.summary`                           | `string`        |          | nonempty  | JSON summary, recreated  |
   * | `binning.momentum`                         | `[n, min, max]` | MeV      | max > min | Momentum                 |
   * | `binning.theta`                            | `[n, min, max]` | rad      | max > min | Polar angle              |
   * | `binning.dp_over_p`                        | `[n, min, max]` |          | max > min | dp/p                     |
   * | `binning.pull`                             | `[n, min, max]` |          | max > min | Pulls                    |
   * | `binning.chi2_ndf`                         | `[n, min, max]` |          | max > min | chi2/ndf                 |
   * | `binning.purity`                           | `[n, min, max]` |          | max > min | Purity                   |
   * | `binning.radiated_fraction`                | `[n, min, max]` |          | max > min | Radiated fraction (*)    |
   *
   * (*) Also the bins of the electron summary. The `binning` keys are the axes of the histograms, with n >= 1 bins.
   * Every number must be finite.
   *
   * Reference values:
   *
   * | Name                                       | Reference                    | Justification                       |
   * |--------------------------------------------|------------------------------|-------------------------------------|
   * | `min_purity`                               | 0.5                          | Majority of the hits (1)            |
   * | `reconstructable.min_hits`                 | 10                           | Hand-chosen, issue 181 (2)          |
   * | `reconstructable.min_stations_with_digits` | 2                            | Hand-chosen, issue 181 (2)          |
   * | `electrons.photon_threshold`               | 10.0                         | Gamma threshold of edep-sim (3)     |
   * | `genie`                                    | false                        | Not every sample has GENIE (4)      |
   * | `label`                                    | ""                           | Each job sets its own (5)           |
   * | `output.root`                              | "tracker_validation.root"    | A file name; each job sets its own. |
   * | `output.summary`                           | "tracker_validation.json"    | A file name; each job sets its own. |
   * | `binning.momentum`                         | [40, 0.0, 4000.0]            | Presentation only (6)               |
   * | `binning.theta`                            | [36, 0.0, 3.141592653589793] | Presentation only (7)               |
   * | `binning.dp_over_p`                        | [200, -0.5, 0.5]             | Presentation only (8)               |
   * | `binning.pull`                             | [100, -10.0, 10.0]           | Presentation only (9)               |
   * | `binning.chi2_ndf`                         | [100, 0.0, 10.0]             | Presentation only (10)              |
   * | `binning.purity`                           | [20, 0.0, 1.0001]            | Presentation only (11)              |
   * | `binning.radiated_fraction`                | [10, 0.0, 1.0]               | Presentation only (12)              |
   *
   * (1) The particle owns the majority of the hits of the track: the usual definition of a match (issue 181,
   * docs/tracker/validation.md).
   *
   * (2) Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the
   * studies of issues 188, 189 and 190.
   *
   * (3) The gamma threshold of edep-sim: photons are recorded only above about 10 MeV, so the radiated fraction is
   * complete above it (docs/tracker/validation.md).
   *
   * (4) Without GENIE the vertex is the first point of the primary ancestor, which every sample has; the particle guns
   * have no GENIE record. A job on neutrino interactions with their GENIE record may set true.
   *
   * (5) A name of the sample in the summary; each job sets its own.
   *
   * (6) Presentation only, no selection depends on it: 40 bins of 100 MeV up to 4 GeV, the highest momentum of the
   * particle guns.
   *
   * (7) Presentation only, no selection depends on it: 36 bins of 5 deg over [0, pi].
   *
   * (8) Presentation only, no selection depends on it: 200 bins of 0.005 over [-0.5, 0.5].
   *
   * (9) Presentation only, no selection depends on it: 100 bins of 0.2 over [-10, 10].
   *
   * (10) Presentation only, no selection depends on it: 100 bins of 0.1 over [0, 10].
   *
   * (11) Presentation only, no selection depends on it: 20 bins of 0.05; the upper edge is above 1, so that a purity of
   * 1 is in the last bin.
   *
   * (12) Presentation only, no selection depends on it: 10 bins of 0.1; also the bins of the electron summary.
   *
   * The output files are opened at configuration: a path that cannot be written stops the job there, and so does a
   * path already written by another instance of this module in the same program (two entries of the module in one job
   * must name their own `output.root` and `output.summary`).
   *
   * \subsection tracker_validation_writing Writing the output
   * ufw creates one instance of the module per entry of the job, runs all of them in one thread and offers no
   * end-of-job call to a process: the files are written in the destructor, at the end of the job. A failure there is
   * logged as an error and the files may be incomplete; it cannot stop the job, which has already ended.
   *
   * \subsection Dependencies
   * | Type                     | Comment                                                                         |
   * |--------------------------|---------------------------------------------------------------------------------|
   * | `sand::edep_reader`      | Truth of the event, a local of "contexts"                                       |
   * | `sand::genie_reader`     | Only with `genie`: vertex and target nucleus, a local of "contexts"             |
   * | `sand::geoinfo`          | Wires and stations of the tracker                                               |
   * | `sand::root_tgeomanager` | Volumes of the end of each particle and of the vertex                           |
   * | `sand::particle_table`   | Charges, masses and names of the true particles                                 |
   *
   * \subsection Requirements
   * | Name     | Type                          | Comment                                                       |
   * |----------|-------------------------------|---------------------------------------------------------------|
   * | `digi`   | `sand::tracker::digits`       | Digits of the tracker, with their truth                       |
   * | `hits`   | `sand::tracker::tracker_hits` | The store `tracker_hits_store`, made from these digits        |
   * | `tracks` | `sand::tracker::tracks`       | The tracks to validate, whose hits are keys into that store   |
   *
   * \subsection Products
   * None: the output is the ROOT file and the summary.
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::tracker_validation" : {
   *     "min_purity" : 0.5,
   *     "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
   *     "electrons" : { "photon_threshold" : 10.0 },
   *     "genie" : false,
   *     "label" : "gun_mu+_1000MeV",
   *     "output" : { "root" : "val.root", "summary" : "val.json" },
   *     "binning" : { "momentum" : [40, 0.0, 4000.0], "theta" : [36, 0.0, 3.141592653589793],
   *                   "dp_over_p" : [200, -0.5, 0.5], "pull" : [100, -10.0, 10.0], "chi2_ndf" : [100, 0.0, 10.0],
   *                   "purity" : [20, 0.0, 1.0001], "radiated_fraction" : [10, 0.0, 1.0] }
   *   },
   *   "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "tracks" : "ideal_tracks" },
   *   "prods" : {}
   * }
   * \endcode
   */
  tracker_validation::tracker_validation()
    : process({{"digi", "sand::tracker::digits"},
               {"hits", "sand::tracker::tracker_hits"},
               {"tracks", "sand::tracker::tracks"}},
              {}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::tracker_validation";

    /// The histograms with a binning key, binning.<name>
    constexpr const char* s_axis_names[] = {"momentum", "theta",  "dp_over_p",        "pull",
                                            "chi2_ndf", "purity", "radiated_fraction"};

    namespace val                     = sand::tracker::validation;
    namespace mc                      = sand::tracker::mc_truth;
    using tt                          = sand::tracker::track;

    /// The value at the dotted path of cfg (e.g. "output.root"); the group on the way must be an object.
    const ufw::json& required(const ufw::json& cfg, std::string_view path) {
      auto const dot = path.find('.');
      if (!cfg.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: the configuration must be an object of keys, got {}.", s_name, cfg.dump()));
      }
      std::string const head(path.substr(0, dot));
      if (!cfg.contains(head)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, path));
      }
      if (dot == std::string_view::npos) {
        return cfg.at(head);
      }
      auto const& group = cfg.at(head);
      if (!group.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be an object of keys, got {}.", s_name, head, group.dump()));
      }
      std::string const key(path.substr(dot + 1));
      if (!group.contains(key)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, path));
      }
      return group.at(key);
    }

    /// The number v of the key; its range is checked once all the keys are read.
    double number(const ufw::json& v, std::string_view key) {
      if (!v.is_number()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a number, got {}.", s_name, key, v.dump()));
      }
      return v.get<double>();
    }

    /// The non-negative integer v of the key; its range is checked once all the keys are read.
    std::size_t count(const ufw::json& v, std::string_view key) {
      if (!v.is_number_integer() || v.get<long long>() < 0) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be a non-negative integer, got {}.", s_name, key, v.dump()));
      }
      return v.get<std::size_t>();
    }

    /// The string v of the key.
    std::string text(const ufw::json& v, std::string_view key) {
      if (!v.is_string()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a string, got {}.", s_name, key, v.dump()));
      }
      return v.get<std::string>();
    }

    /// The checks of the settings shared by the validations, once all the keys are read: NaN, s_unset_count and an
    /// empty path (not set) fail them.
    void check_common(double min_purity, const val::reconstructable_cut& cut, const std::string& root_path,
                      const std::string& summary_path) {
      if (!(min_purity > 0.) || !(min_purity <= 1.)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'min_purity' must be a number in (0, 1], got {}.", s_name, min_purity));
      }
      if (auto const problem = val::check(cut)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: {}", s_name, *problem));
      }
      for (auto const& [key, p] : {std::pair<const char*, const std::string&>{"output.root", root_path},
                                   std::pair<const char*, const std::string&>{"output.summary", summary_path}}) {
        if (p.empty()) {
          UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a nonempty path, got \"\".", s_name, key));
        }
      }
    }

    /// Polar angle from +z of a direction of slopes tx, ty and sign of p_z direction [rad].
    double polar_angle(double tx, double ty, int direction) {
      double const a = std::atan(std::hypot(tx, ty));
      return direction > 0 ? a : TMath::Pi() - a;
    }

    /// Kind of target of the node of a point, from the last component of its path.
    tracker_validation::target_material target_of(std::string_view path, mc::end_volume kind) {
      using tm = tracker_validation::target_material;
      if (kind != mc::end_volume::target) {
        return tm::none;
      }
      auto const slash = path.rfind('/');
      auto const node  = slash == std::string_view::npos ? path : path.substr(slash + 1);
      if (node.find("C3H6Target") != std::string_view::npos) {
        return tm::c3h6;
      }
      if (node.find("CTarget") != std::string_view::npos) {
        return tm::c;
      }
      return tm::other;
    }

    /// Statistics of the summary of a sample of values: core, median, half width 16-84%, tails.
    ufw::json sample_summary(const std::vector<double>& v, bool pull) {
      auto const c       = val::core(v);
      ufw::json j        = ufw::json::object();
      j["n"]             = c.n;
      j["core_mean"]     = c.mean;
      j["core_sigma"]    = c.sigma;
      j["median"]        = val::quantile(v, 0.5);
      j["half_width_68"] = (val::quantile(v, 0.84) - val::quantile(v, 0.16)) / 2.;
      if (pull) {
        j["tail_3"] = val::tail_fraction(v, 3.);
      } else {
        std::vector<double> scaled;
        scaled.reserve(v.size());
        for (double x : v) {
          scaled.push_back(c.sigma > 0. ? (x - c.mean) / c.sigma : val::s_nan);
        }
        j["tail_3"] = val::tail_fraction(scaled, 3.);
      }
      return j;
    }

    /// NaN as null in the summary: JSON has no NaN.
    void nan_to_null(ufw::json& j) {
      if (j.is_object() || j.is_array()) {
        for (auto& x : j) {
          nan_to_null(x);
        }
      } else if (j.is_number_float() && !std::isfinite(j.get<double>())) {
        j = nullptr;
      }
    }

    const char* const s_pull_names[tt::state_size] = {"x", "y", "tx", "ty", "qop", "t"};

    /// Output paths held by the instances of the module alive in the program, as absolute normal paths.
    std::set<std::string> s_paths_in_use;
    std::mutex s_paths_mutex; ///< Guards s_paths_in_use

    /// Absolute normal form of `path`, to compare two spellings of the same file.
    std::string normal_path(const std::string& path) {
      try {
        return std::filesystem::weakly_canonical(std::filesystem::absolute(path)).string();
      } catch (const std::filesystem::filesystem_error& e) {
        UFW_ERROR("{}: invalid output path '{}': {}", s_name, path, e.what());
      }
    }

    /// Logs a failure to write an output at the end of the job, without throwing: it runs in a destructor.
    void log_write_failure(std::string_view what, const std::string& path, std::string_view reason) noexcept {
      try {
        UFW_ERROR("{}: the {} '{}' could not be written: {}", s_name, what, path, reason);
      } catch (...) {
        // UFW_ERROR logs, then throws: the log is what is wanted
      }
    }

  } // namespace

  void tracker_validation::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read, the ranges once
    // all the keys are read, so that a key left out of the reading fails them with its value not set
    m_min_purity   = number(required(cfg, "min_purity"), "min_purity");
    m_cut.min_hits = count(required(cfg, "reconstructable.min_hits"), "reconstructable.min_hits");
    m_cut.min_stations_with_digits =
        count(required(cfg, "reconstructable.min_stations_with_digits"), "reconstructable.min_stations_with_digits");
    m_photon_threshold = number(required(cfg, "electrons.photon_threshold"), "electrons.photon_threshold");

    auto const& genie = required(cfg, "genie");
    if (!genie.is_boolean()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'genie' must be true or false, got {}.", s_name, genie.dump()));
    }
    m_genie = genie.get<bool>();

    m_label        = text(required(cfg, "label"), "label");
    m_root_path    = text(required(cfg, "output.root"), "output.root");
    m_summary_path = text(required(cfg, "output.summary"), "output.summary");

    m_axes.clear();
    for (auto const* name : s_axis_names) {
      std::string const key = std::string("binning.") + name;
      auto const& v         = required(cfg, key);
      if (!v.is_array() || v.size() != 3 || !v[0].is_number_integer() || v[0].get<long long>() < 0
          || v[0].get<long long>() > std::numeric_limits<int>::max() || !v[1].is_number() || !v[2].is_number()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be [bins, min, max], got {}.", s_name, key, v.dump()));
      }
      m_axes[name] = {v[0].get<int>(), v[1].get<double>(), v[2].get<double>()};
    }

    // The ranges, once all the keys are read: NaN, the sentinels and an empty path (not set) fail them
    check_common(m_min_purity, m_cut, m_root_path, m_summary_path);
    if (!std::isfinite(m_photon_threshold) || !(m_photon_threshold >= 0.)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'electrons.photon_threshold' must be a finite number >= 0, got {}.", s_name,
                             m_photon_threshold));
    }
    for (auto const* name : s_axis_names) {
      auto const it = m_axes.find(name);
      axis const a  = it == m_axes.end() ? axis{} : it->second;
      if (a.bins < 1 || !std::isfinite(a.min) || !std::isfinite(a.max) || !(a.max > a.min)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'binning.{}' must be [bins >= 1, min, max > min], got [{}, {}, {}].", s_name, name,
                               a.bins, a.min, a.max));
      }
    }

    claim_output(m_root_path);
    claim_output(m_summary_path);
    m_summary.open(m_summary_path, std::ios::out | std::ios::trunc);
    if (!m_summary) {
      UFW_ERROR("{}: cannot open the summary file '{}' for writing.", s_name, m_summary_path);
    }
    m_file = std::make_unique<TFile>(m_root_path.c_str(), "RECREATE");
    if (m_file->IsZombie()) {
      m_file.reset();
      UFW_ERROR("{}: cannot open the ROOT file '{}' for writing.", s_name, m_root_path);
    }
    book();
  }

  void tracker_validation::claim_output(const std::string& path) {
    auto const key = normal_path(path);
    std::lock_guard<std::mutex> const lock(s_paths_mutex);
    if (!s_paths_in_use.insert(key).second) {
      UFW_ERROR("{}: the output file '{}' is already written by this or another instance of {}; give each instance its "
                "own output.root and output.summary.",
                s_name, path, s_name);
    }
    m_claimed_paths.push_back(key);
  }

  void tracker_validation::book() {
    TDirectory::TContext const in_file(m_file.get());
    auto const h1 = [this](const char* name, const char* title, const char* ax) {
      auto const& a = m_axes.at(ax);
      m_h1[name]    = new TH1D(name, title, a.bins, a.min, a.max);
    };
    auto const h2 = [this](const char* name, const char* title, const char* ax, const char* ay) {
      auto const& a = m_axes.at(ax);
      auto const& b = m_axes.at(ay);
      m_h2[name]    = new TH2D(name, title, a.bins, a.min, a.max, b.bins, b.min, b.max);
    };
    auto const eff = [this](const char* name, const char* title, const char* ax) {
      auto const& a = m_axes.at(ax);
      auto* e       = new TEfficiency(name, title, a.bins, a.min, a.max);
      e->SetDirectory(m_file.get());
      m_eff[name] = e;
    };
    eff("efficiency_p", "Efficiency;true |p| at production [MeV];efficiency", "momentum");
    eff("efficiency_theta", "Efficiency;true polar angle at production [rad];efficiency", "theta");
    eff("fake_rate_p", "Fake rate;true |p| at the start of the track [MeV];fake rate", "momentum");
    eff("clone_rate_p", "Clone rate;true |p| at the start of the track [MeV];clone rate", "momentum");
    h1("purity", "Hit purity of the tracks;purity;tracks", "purity");
    h1("dp_over_p", "Momentum at the start of the track;(p_{fit} - p_{true}) / p_{true};tracks", "dp_over_p");
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      std::string const name  = std::string("pull_") + s_pull_names[k];
      std::string const title = std::string("Pull of ") + s_pull_names[k] + " at the start of the track;pull;tracks";
      h1(name.c_str(), title.c_str(), "pull");
    }
    h1("chi2_ndf", "Fit quality;#chi^{2}/ndf;tracks", "chi2_ndf");
    h2("dp_over_p_vs_p", "Momentum at the start of the track;true |p| [MeV];(p_{fit} - p_{true}) / p_{true}",
       "momentum", "dp_over_p");
    h1("electron_photon_fraction", "e^{#pm}: energy radiated in photons;fraction;particles", "radiated_fraction");
    h1("electron_loss_fraction", "e^{#pm}: energy lost;fraction;particles", "radiated_fraction");
    h2("electron_dp_over_p_vs_photon_fraction", "e^{#pm};radiated fraction;(p_{fit} - p_{true}) / p_{true}",
       "radiated_fraction", "dp_over_p");
    h2("electron_dp_over_p_vs_loss_fraction", "e^{#pm};lost fraction;(p_{fit} - p_{true}) / p_{true}",
       "radiated_fraction", "dp_over_p");

    m_tracks_tree = new TTree("tracks", "Tracks against the truth, one row per track");
    auto& r       = m_track_row;
    m_tracks_tree->Branch("event", &r.event);
    m_tracks_tree->Branch("index", &r.index);
    m_tracks_tree->Branch("status", &r.status);
    m_tracks_tree->Branch("reason", &r.reason);
    m_tracks_tree->Branch("fit_hypothesis", &r.fit_hypothesis);
    m_tracks_tree->Branch("direction", &r.direction);
    m_tracks_tree->Branch("z_direction", &r.z_direction);
    m_tracks_tree->Branch("sites", &r.sites);
    m_tracks_tree->Branch("hits", &r.hits);
    m_tracks_tree->Branch("particle", &r.particle);
    m_tracks_tree->Branch("owned", &r.owned);
    m_tracks_tree->Branch("purity", &r.purity);
    m_tracks_tree->Branch("track_class", &r.track_class);
    m_tracks_tree->Branch("pdg", &r.pdg);
    m_tracks_tree->Branch("charge", &r.charge);
    m_tracks_tree->Branch("primary", &r.primary);
    m_tracks_tree->Branch("reconstructable", &r.reconstructable);
    m_tracks_tree->Branch("p_start", &r.p_start);
    m_tracks_tree->Branch("theta_start", &r.theta_start);
    m_tracks_tree->Branch("p_production", &r.p_production);
    m_tracks_tree->Branch("theta_production", &r.theta_production);
    m_tracks_tree->Branch("chi2", &r.chi2);
    m_tracks_tree->Branch("ndf", &r.ndf);
    m_tracks_tree->Branch("dp_over_p", &r.dp_over_p);
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      m_tracks_tree->Branch((std::string("pull_") + s_pull_names[k]).c_str(), &r.pulls[k]);
      m_tracks_tree->Branch((std::string("residual_") + s_pull_names[k]).c_str(), &r.residuals[k]);
    }
    m_tracks_tree->Branch("sides_correct", &r.sides_correct);
    m_tracks_tree->Branch("sides_checked", &r.sides_checked);
    m_tracks_tree->Branch("photon_fraction", &r.photon_fraction);
    m_tracks_tree->Branch("loss_fraction", &r.loss_fraction);
    m_tracks_tree->Branch("hyp_code", &r.hyp_code);
    m_tracks_tree->Branch("hyp_status", &r.hyp_status);
    m_tracks_tree->Branch("hyp_chi2_ndf", &r.hyp_chi2_ndf);
    m_tracks_tree->Branch("hyp_dp_over_p", &r.hyp_dp_over_p);
    m_tracks_tree->Branch("hyp_pull_qop", &r.hyp_pull_qop);

    m_particles_tree = new TTree("particles", "Reconstructable true particles, one row per particle");
    auto& q          = m_particle_row;
    m_particles_tree->Branch("event", &q.event);
    m_particles_tree->Branch("track_id", &q.track_id);
    m_particles_tree->Branch("pdg", &q.pdg);
    m_particles_tree->Branch("charge", &q.charge);
    m_particles_tree->Branch("primary", &q.primary);
    m_particles_tree->Branch("hits", &q.hits);
    m_particles_tree->Branch("n_stations_with_digits", &q.n_stations_with_digits);
    m_particles_tree->Branch("stations_with_digits", &q.stations_with_digits);
    m_particles_tree->Branch("p_production", &q.p_production);
    m_particles_tree->Branch("theta_production", &q.theta_production);
    m_particles_tree->Branch("p_first", &q.p_first);
    m_particles_tree->Branch("found", &q.found);
    m_particles_tree->Branch("track", &q.track);
    m_particles_tree->Branch("clones", &q.clones);
    m_particles_tree->Branch("purity", &q.purity);
    m_particles_tree->Branch("stops", &q.stops);
    m_particles_tree->Branch("end_volume", &q.end_volume);
    m_particles_tree->Branch("photon_fraction", &q.photon_fraction);
    m_particles_tree->Branch("loss_fraction", &q.loss_fraction);
    m_particles_tree->Branch("vertex_x", &q.vertex_x);
    m_particles_tree->Branch("vertex_y", &q.vertex_y);
    m_particles_tree->Branch("vertex_z", &q.vertex_z);
    m_particles_tree->Branch("vertex_volume", &q.vertex_volume);
    m_particles_tree->Branch("vertex_target", &q.vertex_target);
    m_particles_tree->Branch("nucleus_pdg", &q.nucleus_pdg);
  }

  /// \brief Associates the tracks of the event with the true particles and fills the ntuples and histograms.
  void tracker_validation::run() {
    namespace kf        = sand::tracker::kalman;
    auto const& digits  = get<sand::tracker::digits>("digi");
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& tracks  = get<sand::tracker::tracks>("tracks");
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    auto const& table   = instance<sand::particle_table>();
    auto const& tree    = instance<sand::edep_reader>();
    auto& navigator     = *instance<sand::root_tgeomanager>().navigator();
    long const event    = static_cast<long>(ufw::context::current()->id());
    ++m_events;

    auto const truth = mc::make_event_truth(tree, digits, geo, navigator, table);

    // Stations of the tracker, by address
    std::map<const void*, int> station_index;
    for (std::size_t k = 0; k < tracker.stations().size(); ++k) {
      station_index[tracker.stations()[k].get()] = static_cast<int>(k);
    }
    auto const digit_of = [&](std::size_t key) {
      if (key >= hits.size()) {
        UFW_ERROR("{}: a track has the hit {}, beyond the {} hits of the store.", s_name, key, hits.size());
      }
      std::size_t const d = hits[key].digit();
      if (d >= digits.size()) {
        UFW_ERROR("{}: hit {} is made from digit {}, beyond the {} digits: the hits must be made from these digits.",
                  s_name, key, d, digits.size());
      }
      return d;
    };

    // What the tracks and the particles need of each true particle
    struct particle_info {
      const mc::particle_truth* truth{nullptr};
      bool primary{false};
      double p_production{val::s_nan};
      double theta_production{val::s_nan};
      double photon_fraction{val::s_nan};
      double loss_fraction{val::s_nan};
      std::set<int> stations_with_digits;
      bool reconstructable{false};
    };
    std::map<int, particle_info> info;
    for (auto const& p : truth.particles) {
      particle_info pi;
      pi.truth      = &p;
      auto const tr = tree.GetTrajectory(p.track_id);
      if (tr != tree.end()) {
        pi.primary          = tr->GetParentId() == -1;
        auto const& p0      = tr->GetInitialMomentum();
        double const pt     = std::hypot(p0.X(), p0.Y());
        pi.p_production     = std::hypot(pt, p0.Z());
        pi.theta_production = std::atan2(pt, p0.Z());
        if (!p.digits.empty()) {
          auto const& first = p.digit_states.front();
          auto const& last  = p.digit_states.back();
          double const mass = table.mass(p.pdg);
          if (first && last) {
            pi.loss_fraction = val::energy_loss_fraction(first->p, last->p, mass);
          }
          std::vector<val::emitted_photon> photons;
          for (auto const& child : tr->GetChildrenTrajectories()) {
            if (child.GetPDGCode() != 22) {
              continue;
            }
            auto const points = child.GetTrajectoryPointsVect();
            if (!points.empty()) {
              photons.push_back({points.front().GetPosition().T(), child.GetInitialMomentum().T()});
            }
          }
          double const t_a = truth.digits[p.digits.front()].time;
          double const t_b = truth.digits[p.digits.back()].time;
          pi.photon_fraction =
              first ? val::radiated_fraction(photons, t_a, t_b, m_photon_threshold, std::hypot(first->p, mass))
                    : val::s_nan;
        }
      }
      for (std::size_t d : p.digits) {
        pi.stations_with_digits.insert(station_index.at(tracker.wire_at(digits[d].channel()).parent));
      }
      pi.reconstructable = val::reconstructable(p.charge, p.digits.size(), pi.stations_with_digits.size(), m_cut);
      if (m_names.find(p.pdg) == m_names.end()) {
        m_names[p.pdg] = table.at(p.pdg).name;
      }
      info.emplace(p.track_id, std::move(pi));
    }

    // Association and classes of the tracks
    std::vector<std::vector<std::size_t>> track_digits;
    std::vector<val::association> assoc;
    for (auto const& t : tracks) {
      std::vector<std::size_t> ds;
      for (std::size_t key : val::distinct_hits(t)) {
        ds.push_back(digit_of(key));
      }
      assoc.push_back(val::associate(ds, truth.digits, m_min_purity));
      track_digits.push_back(std::move(ds));
    }
    auto const classes = val::classify(assoc);

    // True state of particle p on the plane of site s: from the first digit of the site that p owns, or its crossing
    // of the plane closest in time to the fitted time (the true time of the first digit if not fitted)
    auto const true_state = [&](const mc::particle_truth& p, const tt::site& s) -> const mc::plane_crossing* {
      for (auto const& h : s.hits) {
        std::size_t const d = digit_of(h.hit.get());
        if (truth.digits[d].owner != p.track_id) {
          continue;
        }
        auto const it = std::find(p.digits.begin(), p.digits.end(), d);
        if (it != p.digits.end()) {
          auto const& st = p.digit_states[static_cast<std::size_t>(it - p.digits.begin())];
          return st ? &*st : nullptr;
        }
      }
      if (s.hits.empty()) {
        return nullptr;
      }
      double const t =
          std::isfinite(s.state[tt::T]) ? s.state[tt::T] : truth.digits[digit_of(s.hits.front().hit.get())].time;
      return p.crossing_at(s.z, t);
    };

    for (std::size_t i = 0; i < tracks.size(); ++i) {
      auto const& t    = tracks[i];
      auto const& a    = assoc[i];
      auto& r          = m_track_row;
      r                = track_row{};
      r.event          = event;
      r.index          = static_cast<int>(i);
      r.status         = static_cast<int>(t.status);
      r.reason         = t.reason;
      r.fit_hypothesis = t.fit_hypothesis;
      r.direction      = static_cast<int>(t.direction);
      r.z_direction    = t.z_direction;
      r.sites          = static_cast<int>(t.sites.size());
      r.hits           = static_cast<int>(a.hits);
      r.particle       = a.particle;
      r.owned          = static_cast<int>(a.owned);
      r.purity         = a.purity;
      r.track_class    = static_cast<int>(classes[i]);
      r.chi2           = t.chi2;
      r.ndf            = t.ndf;

      auto const pit                  = info.find(a.particle);
      const mc::plane_crossing* start = nullptr;
      if (pit != info.end()) {
        auto const& pi     = pit->second;
        auto const& p      = *pi.truth;
        r.pdg              = p.pdg;
        r.charge           = p.charge;
        r.primary          = pi.primary;
        r.reconstructable  = pi.reconstructable;
        r.p_production     = pi.p_production;
        r.theta_production = pi.theta_production;
        r.photon_fraction  = pi.photon_fraction;
        r.loss_fraction    = pi.loss_fraction;
        if (!t.sites.empty()) {
          start = true_state(p, t.sites.front());
        }
        if (start != nullptr) {
          r.p_start     = start->p;
          r.theta_start = polar_angle(start->tx, start->ty, start->direction);
        }
        if (t.fitted() && start != nullptr) {
          auto const c = val::compare_state(t.sites.front(), *start, p.charge);
          r.dp_over_p  = c.dp_over_p;
          r.pulls      = c.pulls;
          r.residuals  = c.residuals;
        }
        if (t.fitted()) {
          // Left-right sides of the digits of the particle, on the sites where it has a true state
          int checked = 0, correct = 0;
          for (auto const& s : t.sites) {
            auto const* ts = true_state(p, s);
            if (ts == nullptr) {
              continue;
            }
            std::map<std::size_t, std::vector<const tt::hit_on_track*>> by_hit;
            for (auto const& h : s.hits) {
              by_hit[h.hit.get()].push_back(&h);
            }
            for (auto const& [key, cand] : by_hit) {
              std::size_t const d = digit_of(key);
              if (truth.digits[d].owner != p.track_id || cand.size() != 2) {
                continue;
              }
              auto const w = kf::to_wire_geometry(tracker.wire_at(hits[key].channel()));
              double ux, uy;
              w.along(ux, uy);
              int const side = val::true_side(ts->x, ts->y, w.head()[0], w.head()[1], ux, uy);
              ++checked;
              correct += val::side_correct(*cand[0], *cand[1], side) ? 1 : 0;
            }
          }
          r.sides_checked = checked;
          r.sides_correct = checked > 0 ? static_cast<double>(correct) / checked : val::s_nan;
        }
        for (auto const& h : t.hypotheses) {
          r.hyp_code.push_back(h.hypothesis);
          r.hyp_status.push_back(static_cast<int>(h.status));
          r.hyp_chi2_ndf.push_back(h.ndf > 0. ? h.chi2 / h.ndf : val::s_nan);
          auto const c = start != nullptr && h.status == tt::fit_status::ok
                           ? val::compare_hypothesis(h, *start, p.charge)
                           : val::state_comparison{};
          r.hyp_dp_over_p.push_back(c.dp_over_p);
          r.hyp_pull_qop.push_back(c.pulls[tt::QOP]);
        }
      }

      // Histograms
      if (std::isfinite(r.purity)) {
        m_h1["purity"]->Fill(r.purity);
      }
      if (std::isfinite(r.p_start)) {
        m_eff["fake_rate_p"]->Fill(classes[i] == val::track_class::fake, r.p_start);
        m_eff["clone_rate_p"]->Fill(classes[i] == val::track_class::clone, r.p_start);
      }
      if (classes[i] == val::track_class::matched && t.fitted()) {
        m_h1["dp_over_p"]->Fill(r.dp_over_p);
        for (std::size_t k = 0; k < tt::state_size; ++k) {
          m_h1[std::string("pull_") + s_pull_names[k]]->Fill(r.pulls[k]);
        }
        if (r.ndf > 0.) {
          m_h1["chi2_ndf"]->Fill(r.chi2 / r.ndf);
        }
        m_h2["dp_over_p_vs_p"]->Fill(r.p_start, r.dp_over_p);
        if (std::abs(r.pdg) == 11) {
          m_h2["electron_dp_over_p_vs_photon_fraction"]->Fill(r.photon_fraction, r.dp_over_p);
          m_h2["electron_dp_over_p_vs_loss_fraction"]->Fill(r.loss_fraction, r.dp_over_p);
        }
      }
      m_tracks_tree->Fill();
      m_track_rows.push_back(r);
    }

    // Reconstructable particles
    std::size_t const particles_before = m_particle_rows.size();
    std::map<int, int> primary_match, clones;
    for (std::size_t i = 0; i < tracks.size(); ++i) {
      if (classes[i] == val::track_class::matched) {
        primary_match[assoc[i].particle] = static_cast<int>(i);
      } else if (classes[i] == val::track_class::clone) {
        ++clones[assoc[i].particle];
      }
    }
    std::function<int(int)> top_ancestor = [&](int id) {
      auto const tr = tree.GetTrajectory(id);
      if (tr == tree.end() || tr->GetParentId() < 0) {
        return id;
      }
      return top_ancestor(tr->GetParentId());
    };
    for (auto const& [id, pi] : info) {
      if (!pi.reconstructable) {
        continue;
      }
      auto const& p            = *pi.truth;
      auto& q                  = m_particle_row;
      q                        = particle_row{};
      q.event                  = event;
      q.track_id               = id;
      q.pdg                    = p.pdg;
      q.charge                 = p.charge;
      q.primary                = pi.primary;
      q.hits                   = static_cast<int>(p.digits.size());
      q.n_stations_with_digits = static_cast<int>(pi.stations_with_digits.size());
      q.stations_with_digits.assign(pi.stations_with_digits.begin(), pi.stations_with_digits.end());
      q.p_production     = pi.p_production;
      q.theta_production = pi.theta_production;
      q.p_first          = !p.digit_states.empty() && p.digit_states.front() ? p.digit_states.front()->p : val::s_nan;
      auto const m       = primary_match.find(id);
      q.found            = m != primary_match.end();
      q.track            = q.found ? m->second : -1;
      q.purity           = q.found ? assoc[static_cast<std::size_t>(m->second)].purity : val::s_nan;
      q.clones           = clones.count(id) ? clones.at(id) : 0;
      q.stops            = p.stops_in_tracker();
      q.end_volume       = static_cast<int>(p.end);
      q.photon_fraction  = pi.photon_fraction;
      q.loss_fraction    = pi.loss_fraction;

      // Vertex of the interaction of the particle
      auto const tr = tree.GetTrajectory(top_ancestor(id));
      if (m_genie && tr != tree.end()) {
        auto const& genie = instance<sand::genie_reader>();
        for (std::size_t k = 0; k < genie.events_.size(); ++k) {
          if (genie.events_[k].InteractionNumber_ != tr->GetInteractionNumber()) {
            continue;
          }
          constexpr double m_to_mm = 1000.;
          q.vertex_x               = genie.events_[k].EvtVtx_[0] * m_to_mm;
          q.vertex_y               = genie.events_[k].EvtVtx_[1] * m_to_mm;
          q.vertex_z               = genie.events_[k].EvtVtx_[2] * m_to_mm;
          if (k < genie.stdHeps_.size() && genie.stdHeps_[k].Pdg_.size() > 1) {
            q.nucleus_pdg = genie.stdHeps_[k].Pdg_[static_cast<int>(StdHepIndex::tgt)];
          }
          break;
        }
      } else if (tr != tree.end()) {
        auto const points = tr->GetTrajectoryPointsVect();
        if (!points.empty()) {
          q.vertex_x = points.front().GetPosition().X();
          q.vertex_y = points.front().GetPosition().Y();
          q.vertex_z = points.front().GetPosition().Z();
        }
      }
      if (std::isfinite(q.vertex_x)) {
        navigator.FindNode(q.vertex_x, q.vertex_y, q.vertex_z);
        std::string const path = navigator.GetPath();
        auto const kind        = mc::end_volume_kind(path, tracker.path());
        q.vertex_volume        = static_cast<int>(kind);
        q.vertex_target        = static_cast<int>(target_of(path, kind));
      }

      if (std::isfinite(q.p_production)) {
        m_eff["efficiency_p"]->Fill(q.found, q.p_production);
        m_eff["efficiency_theta"]->Fill(q.found, q.theta_production);
      }
      if (std::abs(q.pdg) == 11) {
        m_h1["electron_photon_fraction"]->Fill(q.photon_fraction);
        m_h1["electron_loss_fraction"]->Fill(q.loss_fraction);
      }
      m_particles_tree->Fill();
      m_particle_rows.push_back(q);
    }

    UFW_DEBUG("{}: event {}: {} tracks, {} reconstructable particles.", s_name, event, tracks.size(),
              m_particle_rows.size() - particles_before);
  }

  void tracker_validation::write_summary() {
    auto const name_of = [this](int pdg) {
      auto const it = m_names.find(pdg);
      return it != m_names.end() ? it->second : std::to_string(pdg);
    };
    ufw::json s   = ufw::json::object();
    s["label"]    = m_label;
    s["events"]   = m_events;
    s["settings"] = {{"min_purity", m_min_purity},
                     {"min_hits", m_cut.min_hits},
                     {"min_stations_with_digits", m_cut.min_stations_with_digits},
                     {"photon_threshold", m_photon_threshold},
                     {"genie", m_genie}};

    // Tracks: matched, clones, fakes, purity
    auto track_rates = [](const std::vector<const track_row*>& rows) {
      std::size_t matched = 0, clone = 0, fake = 0;
      std::vector<double> purity;
      for (auto const* r : rows) {
        matched += r->track_class == static_cast<int>(val::track_class::matched);
        clone += r->track_class == static_cast<int>(val::track_class::clone);
        fake += r->track_class == static_cast<int>(val::track_class::fake);
        purity.push_back(r->purity);
      }
      double const n  = static_cast<double>(rows.size());
      ufw::json j     = {{"tracks", rows.size()}, {"matched", matched}, {"clones", clone}, {"fakes", fake}};
      j["clone_rate"] = rows.empty() ? val::s_nan : clone / n;
      j["fake_rate"]  = rows.empty() ? val::s_nan : fake / n;
      double sum      = 0.;
      std::size_t np  = 0;
      for (double x : purity) {
        if (std::isfinite(x)) {
          sum += x;
          ++np;
        }
      }
      j["purity_mean"] = np > 0 ? sum / static_cast<double>(np) : val::s_nan;
      return j;
    };
    std::map<std::string, std::vector<const track_row*>> by_species;
    std::vector<const track_row*> all_rows;
    for (auto const& r : m_track_rows) {
      all_rows.push_back(&r);
      by_species[r.pdg != 0 ? name_of(r.pdg) : std::string("none")].push_back(&r);
    }
    s["tracks"]            = track_rates(all_rows);
    s["tracks_by_species"] = ufw::json::object();
    for (auto const& [name, rows] : by_species) {
      s["tracks_by_species"][name] = track_rates(rows);
    }

    // Efficiency
    auto efficiency = [](const std::vector<const particle_row*>& rows) {
      std::size_t found = 0;
      for (auto const* q : rows) {
        found += q->found;
      }
      return ufw::json{{"reconstructable", rows.size()},
                       {"found", found},
                       {"efficiency", rows.empty() ? val::s_nan : static_cast<double>(found) / rows.size()}};
    };
    std::vector<const particle_row*> all_particles;
    std::map<std::string, std::vector<const particle_row*>> particles_by;
    for (auto const& q : m_particle_rows) {
      all_particles.push_back(&q);
      particles_by[name_of(q.pdg)].push_back(&q);
      particles_by[name_of(q.pdg) + (q.primary ? "/primary" : "/secondary")].push_back(&q);
      particles_by[q.primary ? "primary" : "secondary"].push_back(&q);
    }
    s["efficiency"] = {{"all", efficiency(all_particles)}};
    for (auto const& [name, rows] : particles_by) {
      s["efficiency"][name] = efficiency(rows);
    }

    // Fit quality of the primary matches, by group
    auto fit_quality = [](const std::vector<const track_row*>& rows) {
      std::size_t fits = 0, ok = 0, not_fitted = 0;
      std::vector<double> dp, chi2, sides;
      std::array<std::vector<double>, tt::state_size> pulls, residuals;
      for (auto const* r : rows) {
        if (r->status == static_cast<int>(tt::fit_status::not_fitted)) {
          ++not_fitted;
          continue;
        }
        ++fits;
        if (r->status != static_cast<int>(tt::fit_status::ok)) {
          continue;
        }
        ++ok;
        dp.push_back(r->dp_over_p);
        for (std::size_t k = 0; k < tt::state_size; ++k) {
          pulls[k].push_back(r->pulls[k]);
          residuals[k].push_back(r->residuals[k]);
        }
        if (r->ndf > 0.) {
          chi2.push_back(r->chi2 / r->ndf);
        }
        if (r->sides_checked > 0) {
          sides.push_back(r->sides_correct);
        }
      }
      ufw::json j       = {{"tracks", rows.size()}, {"not_fitted", not_fitted}, {"fits", fits}, {"ok", ok}};
      j["success_rate"] = fits > 0 ? static_cast<double>(ok) / fits : val::s_nan;
      j["dp_over_p"]    = sample_summary(dp, false);
      j["pulls"]        = ufw::json::object();
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["pulls"][s_pull_names[k]] = sample_summary(pulls[k], true);
      }
      j["residuals"] = ufw::json::object();
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["residuals"][s_pull_names[k]] = sample_summary(residuals[k], false);
      }
      j["chi2_ndf_median"] = val::quantile(chi2, 0.5);
      double sum           = 0.;
      for (double x : sides) {
        sum += x;
      }
      j["sides_correct"] = sides.empty() ? val::s_nan : sum / static_cast<double>(sides.size());
      return j;
    };
    std::map<std::string, std::vector<const track_row*>> fit_groups;
    for (auto const& r : m_track_rows) {
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      std::string const dir    = r.direction == static_cast<int>(tt::fit_direction::along_motion) ? "along" : "against";
      std::string const origin = r.primary ? "primary" : "secondary";
      std::string const sp     = name_of(r.pdg);
      for (auto const& g : {std::string("all"), dir, origin + "/" + dir, sp, sp + "/" + origin + "/" + dir}) {
        fit_groups[g].push_back(&r);
      }
    }
    s["fit"] = ufw::json::object();
    for (auto const& [name, rows] : fit_groups) {
      s["fit"][name] = fit_quality(rows);
    }

    // Hypothesis summaries of the primary matches, by true species and hypothesis
    s["hypotheses"] = ufw::json::object();
    std::map<std::string, std::map<int, std::array<std::vector<double>, 3>>> hyp_values; // chi2/ndf, dp/p, pull
    std::map<std::string, std::map<int, std::array<std::size_t, 2>>> hyp_counts;         // fits, ok
    for (auto const& r : m_track_rows) {
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      for (std::size_t k = 0; k < r.hyp_code.size(); ++k) {
        auto& c = hyp_counts[name_of(r.pdg)][r.hyp_code[k]];
        ++c[0];
        if (r.hyp_status[k] != static_cast<int>(tt::fit_status::ok)) {
          continue;
        }
        ++c[1];
        auto& v = hyp_values[name_of(r.pdg)][r.hyp_code[k]];
        v[0].push_back(r.hyp_chi2_ndf[k]);
        v[1].push_back(r.hyp_dp_over_p[k]);
        v[2].push_back(r.hyp_pull_qop[k]);
      }
    }
    for (auto const& [sp, by_code] : hyp_counts) {
      for (auto const& [code, c] : by_code) {
        auto const& v                             = hyp_values[sp][code];
        ufw::json j                               = {{"fits", c[0]}, {"ok", c[1]}};
        j["chi2_ndf_median"]                      = val::quantile(v[0], 0.5);
        j["dp_over_p"]                            = sample_summary(v[1], false);
        j["pull_qop"]                             = sample_summary(v[2], true);
        s["hypotheses"][sp][std::to_string(code)] = j;
      }
    }

    // Electrons and positrons
    std::vector<const particle_row*> e_particles;
    for (auto const& q : m_particle_rows) {
      if (std::abs(q.pdg) == 11) {
        e_particles.push_back(&q);
      }
    }
    ufw::json e          = efficiency(e_particles);
    std::size_t e_tracks = 0, e_not_fitted = 0;
    std::map<std::string, std::size_t> reasons;
    auto const& rf = m_axes.at("radiated_fraction");
    std::vector<std::vector<const track_row*>> by_photon(static_cast<std::size_t>(rf.bins));
    std::vector<std::vector<const track_row*>> by_loss(static_cast<std::size_t>(rf.bins));
    auto const bin_of = [&rf](double f) {
      if (!(f >= rf.min) || !(f < rf.max)) {
        return -1;
      }
      return static_cast<int>((f - rf.min) / (rf.max - rf.min) * rf.bins);
    };
    for (auto const& r : m_track_rows) {
      if (std::abs(r.pdg) != 11 || r.track_class == static_cast<int>(val::track_class::fake)) {
        continue;
      }
      ++e_tracks;
      if (r.status == static_cast<int>(tt::fit_status::not_fitted)) {
        ++e_not_fitted;
        ++reasons[r.reason];
      }
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      if (int const b = bin_of(r.photon_fraction); b >= 0 && b < rf.bins) {
        by_photon[static_cast<std::size_t>(b)].push_back(&r);
      }
      if (int const b = bin_of(r.loss_fraction); b >= 0 && b < rf.bins) {
        by_loss[static_cast<std::size_t>(b)].push_back(&r);
      }
    }
    e["tracks"]              = e_tracks;
    e["not_fitted"]          = e_not_fitted;
    e["not_fitted_fraction"] = e_tracks > 0 ? static_cast<double>(e_not_fitted) / e_tracks : val::s_nan;
    e["reasons"]             = ufw::json::object();
    for (auto const& [reason, n] : reasons) {
      e["reasons"][reason] = n;
    }
    auto binned = [&](const std::vector<std::vector<const track_row*>>& groups) {
      ufw::json out = ufw::json::array();
      for (int b = 0; b < rf.bins; ++b) {
        double const lo = rf.min + (rf.max - rf.min) * b / rf.bins;
        double const hi = rf.min + (rf.max - rf.min) * (b + 1) / rf.bins;
        auto j          = fit_quality(groups[static_cast<std::size_t>(b)]);
        out.push_back({{"range", {lo, hi}},
                       {"tracks", j["tracks"]},
                       {"fits", j["fits"]},
                       {"ok", j["ok"]},
                       {"dp_over_p", j["dp_over_p"]}});
      }
      return out;
    };
    e["versus_photon_fraction"] = binned(by_photon);
    e["versus_loss_fraction"]   = binned(by_loss);
    s["electrons"]              = e;

    nan_to_null(s);
    m_summary << s.dump(1) << '\n';
    m_summary.close();
  }

  tracker_validation::~tracker_validation() {
    // The end of the job. No exception may leave a destructor: failures are logged as errors.
    if (m_summary.is_open()) {
      try {
        write_summary();
        if (m_summary.fail()) {
          log_write_failure("summary", m_summary_path, "the stream failed");
        } else {
          UFW_INFO("{}: {} events, {} tracks, {} reconstructable particles; summary in {}.", s_name, m_events,
                   m_track_rows.size(), m_particle_rows.size(), m_summary_path);
        }
      } catch (const std::exception& e) {
        log_write_failure("summary", m_summary_path, e.what());
      } catch (...) {
        log_write_failure("summary", m_summary_path, "unknown exception");
      }
    }
    if (m_file) {
      try {
        m_file->Write(nullptr, TObject::kOverwrite);
        bool failed = m_file->TestBit(TFile::kWriteError);
        m_file->Close();
        failed = failed || m_file->TestBit(TFile::kWriteError);
        if (failed) {
          log_write_failure("ROOT file", m_root_path, "ROOT reported a write error");
        }
      } catch (const std::exception& e) {
        log_write_failure("ROOT file", m_root_path, e.what());
      } catch (...) {
        log_write_failure("ROOT file", m_root_path, "unknown exception");
      }
    }
    std::lock_guard<std::mutex> const lock(s_paths_mutex);
    for (auto const& key : m_claimed_paths) {
      s_paths_in_use.erase(key);
    }
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::tracker_validation)
