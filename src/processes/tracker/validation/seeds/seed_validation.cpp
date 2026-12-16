#include "seed_validation.hpp"

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/engine.hpp>
#include <kalman/track_conversion.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>
#include <seeding/seed_pipeline.hpp>
#include <tracker/digi.h>
#include <tracker/hit.h>
#include <tracker/seed.h>

#include <TDirectory.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGeoNavigator.h>
#include <TMath.h>
#include <TTree.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed_validation
   *
   * \brief Validation of the track seeds of sand::tracker::seed_finder against the Monte Carlo truth, into a ROOT file
   *        and a JSON summary.
   *
   * The sibling of sand::tracker::tracker_validation for the seeds, with the same definitions where they apply
   * (validation_metrics.hpp, docs/tracker/validation.md, section "Seeds"):
   * - association by the majority of the hits of the seed (its distinct digits; a digit counts for its owner), matched
   *   at purity >= `min_purity`; among the matched seeds of a particle the primary match is the one of highest purity,
   *   the others are clones, which for seeds are expected: a particle crossing many stations has several seeds;
   * - reconstructable particles and efficiency as for the tracks: the fraction of reconstructable particles with at
   *   least one matched seed, in total, per species, for primaries and secondaries, versus momentum and polar angle at
   *   production;
   * - seeds per particle (matched seeds of each reconstructable particle) and fake seeds (not matched);
   * - for every matched seed (primary match or clone): residuals and pulls of x, y, tx, ty, q/p and t on the seed
   *   plane against the true state of the particle there (its crossing of the plane closest in time to the seed time),
   *   dp/p and the sign of the charge;
   * - per window, for each pair of matched seeds: the difference of their times against the square root of the sum of
   *   their time variances, and the true difference; the pairs of seeds of different interactions (the interaction of
   *   the top ancestor of the particle) measure how well the seed time separates interactions that share a window;
   * - the seeds whose sand::tracker::kalman::seed_quality(), recomputed with a session of the engine, fails (its
   *   status is not ok): a seeder drops them, so the count is 0 for a seeder that keeps the contract of the seeds.
   *
   * For validation only: it reads the truth library sand_tracker_mc_truth (ctest mc_truth_boundary).
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are those
   * of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                                       | Type     | Unit     | Range    | Description             |
   * |--------------------------------------------|----------|----------|----------|-------------------------|
   * | `min_purity`                               | `double` |          | (0, 1]   | Least purity of a match |
   * | `reconstructable.min_hits`                 | `int`    | digits   | >= 1     | Least owned digits      |
   * | `reconstructable.min_stations_with_digits` | `int`    | stations | >= 1     | Least stations hit      |
   * | `label`                                    | `string` |          |          | Name of the sample      |
   * | `output.root`                              | `string` |          | nonempty | ROOT file, recreated    |
   * | `output.summary`                           | `string` |          | nonempty | JSON summary, recreated |
   *
   * Reference values:
   *
   * | Name                                       | Reference              | Justification                       |
   * |--------------------------------------------|------------------------|-------------------------------------|
   * | `min_purity`                               | 0.5                    | Majority of the hits (1)            |
   * | `reconstructable.min_hits`                 | 10                     | Hand-chosen, issue 181 (2)          |
   * | `reconstructable.min_stations_with_digits` | 2                      | Hand-chosen, issue 181 (2)          |
   * | `label`                                    | ""                     | Each job sets its own (3)           |
   * | `output.root`                              | "seed_validation.root" | A file name; each job sets its own. |
   * | `output.summary`                           | "seed_validation.json" | A file name; each job sets its own. |
   *
   * (1) The particle owns the majority of the hits of the seed: the usual definition of a match (issue 181,
   * docs/tracker/validation.md).
   *
   * (2) Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the
   * studies of issues 188, 189 and 190.
   *
   * (3) A name of the sample in the summary; each job sets its own.
   *
   * Each instance needs its own output files: a path held by another living instance of the module stops the job at
   * configuration.
   *
   * \subsection Dependencies
   * `sand::geoinfo`, `sand::particle_table`, `sand::edep_reader` (the truth of the event), `sand::root_tgeomanager`,
   * `sand::tracker::kalman::engine` (the session of seed_quality()).
   *
   * \subsection Requirements
   * | Name         | Type                          | Comment                                       |
   * |--------------|-------------------------------|-----------------------------------------------|
   * | `digi`       | `sand::tracker::digits`       | The digits the hits were made from            |
   * | `hits`       | `sand::tracker::tracker_hits` | The store `tracker_hits_store`                |
   * | `seeds`      | `sand::tracker::seeds`        | The seeds, from sand::tracker::seed_finder    |
   * | `timeranges` | `sand::reco::timeranges`      | The time windows the seeds were made in       |
   *
   * \subsection Products
   * None. The ROOT file holds the ntuples `seeds`, `particles` and `pairs` and the efficiencies `efficiency_p` and
   * `efficiency_theta`; both files are written at the end of the job (the destructor).
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::seed_validation" : {
   *     "min_purity" : 0.5,
   *     "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
   *     "label" : "gun_mu+_1000MeV",
   *     "output" : { "root" : "seeds_mu+_1000MeV.root", "summary" : "seeds_mu+_1000MeV.json" }
   *   },
   *   "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "seeds" : "tracker_seeds",
   *              "timeranges" : "tracker_timeranges" },
   *   "prods" : {}
   * }
   * \endcode
   */
  seed_validation::seed_validation()
    : process({{"digi", "sand::tracker::digits"},
               {"hits", "sand::tracker::tracker_hits"},
               {"seeds", "sand::tracker::seeds"},
               {"timeranges", "sand::reco::timeranges"}},
              {}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seed_validation";
    namespace val                     = sand::tracker::validation;
    namespace mc                      = sand::tracker::mc_truth;
    using tt                          = sand::tracker::track;

    const char* const s_par_names[tt::state_size] = {"x", "y", "tx", "ty", "qop", "t"};

    /// Edges of the bins of the summary versus momentum [MeV] and polar angle [rad]; the last bin is open
    const std::vector<double> s_p_edges{0., 100., 200., 300., 500., 750., 1000., 1500., 2000., 3000., 5000.};
    const std::vector<double> s_theta_edges{0., 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0, 3.2};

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

    /// Statistics of a sample: core, median, half width 16-84%
    ufw::json sample_summary(const std::vector<double>& v) {
      auto const c       = val::core(v);
      ufw::json j        = ufw::json::object();
      j["n"]             = c.n;
      j["core_mean"]     = c.mean;
      j["core_sigma"]    = c.sigma;
      // Quantiles 0.16 and 0.84: the central 68% (one sigma of a Gaussian); tail beyond 3 core sigma
      j["median"]        = val::quantile(v, 0.5);
      j["half_width_68"] = (val::quantile(v, 0.84) - val::quantile(v, 0.16)) / 2.;
      j["tail_3"]        = val::tail_fraction(v, 3.);
      return j;
    }

    /// Fraction of the values with |x| <= limit, NaN counted as outside; NaN for an empty sample
    double fraction_within(const std::vector<double>& v, double limit) {
      if (v.empty()) {
        return val::s_nan;
      }
      std::size_t n = 0;
      for (double x : v) {
        n += std::abs(x) <= limit;
      }
      return static_cast<double>(n) / static_cast<double>(v.size());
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

    /// Position of x in the bins of edges, the last one open; -1 below the first edge or for NaN
    int bin_of(const std::vector<double>& edges, double x) {
      if (!(x >= edges.front())) {
        return -1;
      }
      for (std::size_t k = 1; k < edges.size(); ++k) {
        if (x < edges[k]) {
          return static_cast<int>(k) - 1;
        }
      }
      return static_cast<int>(edges.size()) - 1;
    }

    std::set<std::string> s_paths_in_use;
    std::mutex s_paths_mutex;

    std::string normal_path(const std::string& path) {
      try {
        return std::filesystem::weakly_canonical(std::filesystem::absolute(path)).string();
      } catch (const std::filesystem::filesystem_error& e) {
        UFW_ERROR("{}: invalid output path '{}': {}", s_name, path, e.what());
      }
    }

    void log_write_failure(std::string_view what, const std::string& path, std::string_view reason) noexcept {
      try {
        UFW_ERROR("{}: the {} '{}' could not be written: {}", s_name, what, path, reason);
      } catch (...) {
        // UFW_ERROR logs, then throws: the log is what is wanted
      }
    }

    /**
     * The least number of views over the stations of the hits of a seed: the views of a station are the distinct
     * directions of the wires of its hits. The seed does not keep its station points; this recomputes their views
     * from its hits, which for sand::tracker::seed_finder are the wires of the groups of its points.
     */
    int least_views(const seed& s, const tracker_hits& hits, const sand::geoinfo::tracker_info& tracker) {
      // Wires of one view are parallel up to rounding: the tolerance of the seed building [rad]
      constexpr double same_direction = sand::tracker::seeding::station_layout::s_same_direction;
      std::map<const void*, std::vector<double>> angles; // per station, the directions of its views
      for (auto const& key : s.hits) {
        auto const& w  = tracker.wire_at(hits[key.get()].channel());
        auto const d   = w.direction();
        double const a = std::atan2(d.y(), d.x());
        auto& v        = angles[w.parent];
        if (std::none_of(v.begin(), v.end(), [&](double b) { return std::abs(a - b) < same_direction; })) {
          v.push_back(a);
        }
      }
      int least = 0;
      for (auto const& [station, v] : angles) {
        least = least == 0 ? static_cast<int>(v.size()) : std::min(least, static_cast<int>(v.size()));
      }
      return least;
    }

  } // namespace

  void seed_validation::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read, the ranges once
    // all the keys are read, so that a key left out of the reading fails them with its value not set
    m_min_purity   = number(required(cfg, "min_purity"), "min_purity");
    m_cut.min_hits = count(required(cfg, "reconstructable.min_hits"), "reconstructable.min_hits");
    m_cut.min_stations_with_digits =
        count(required(cfg, "reconstructable.min_stations_with_digits"), "reconstructable.min_stations_with_digits");
    m_label        = text(required(cfg, "label"), "label");
    m_root_path    = text(required(cfg, "output.root"), "output.root");
    m_summary_path = text(required(cfg, "output.summary"), "output.summary");
    check_common(m_min_purity, m_cut, m_root_path, m_summary_path);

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
    TDirectory::TContext const in_file(m_file.get());
    // Binning of the efficiency histograms: presentation only (100 MeV and 5 deg bins), no selection depends on it
    m_efficiency_p =
        new TEfficiency("efficiency_p", "Seed efficiency;true |p| at production [MeV];efficiency", 40, 0., 4000.);
    m_efficiency_p->SetDirectory(m_file.get());
    m_efficiency_theta = new TEfficiency(
        "efficiency_theta", "Seed efficiency;true polar angle at production [rad];efficiency", 36, 0., TMath::Pi());
    m_efficiency_theta->SetDirectory(m_file.get());

    m_seeds_tree = new TTree("seeds", "Seeds");
    auto& r      = m_seed_row;
    m_seeds_tree->Branch("event", &r.event);
    m_seeds_tree->Branch("index", &r.index);
    m_seeds_tree->Branch("window", &r.window);
    m_seeds_tree->Branch("hits", &r.hits);
    m_seeds_tree->Branch("particle", &r.particle);
    m_seeds_tree->Branch("owned", &r.owned);
    m_seeds_tree->Branch("purity", &r.purity);
    m_seeds_tree->Branch("seed_class", &r.seed_class);
    m_seeds_tree->Branch("pdg", &r.pdg);
    m_seeds_tree->Branch("primary", &r.primary);
    m_seeds_tree->Branch("reconstructable", &r.reconstructable);
    m_seeds_tree->Branch("interaction", &r.interaction);
    m_seeds_tree->Branch("views_min", &r.views_min);
    m_seeds_tree->Branch("z", &r.z);
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      std::string const n = s_par_names[k];
      m_seeds_tree->Branch(n.c_str(), &r.state[k]);
      m_seeds_tree->Branch(("sigma_" + n).c_str(), &r.sigma[k]);
      m_seeds_tree->Branch(("true_" + n).c_str(), &r.truth[k]);
      m_seeds_tree->Branch(("res_" + n).c_str(), &r.residuals[k]);
      m_seeds_tree->Branch(("pull_" + n).c_str(), &r.pulls[k]);
    }
    m_seeds_tree->Branch("p_true", &r.p_true);
    m_seeds_tree->Branch("dp_over_p", &r.dp_over_p);
    m_seeds_tree->Branch("charge_correct", &r.charge_correct);
    m_seeds_tree->Branch("chi2", &r.chi2);
    m_seeds_tree->Branch("ndf", &r.ndf);

    m_particles_tree = new TTree("particles", "Reconstructable particles");
    auto& q          = m_particle_row;
    m_particles_tree->Branch("event", &q.event);
    m_particles_tree->Branch("track_id", &q.track_id);
    m_particles_tree->Branch("pdg", &q.pdg);
    m_particles_tree->Branch("primary", &q.primary);
    m_particles_tree->Branch("interaction", &q.interaction);
    m_particles_tree->Branch("hits", &q.hits);
    m_particles_tree->Branch("n_stations_with_digits", &q.n_stations_with_digits);
    m_particles_tree->Branch("p_production", &q.p_production);
    m_particles_tree->Branch("theta_production", &q.theta_production);
    m_particles_tree->Branch("found", &q.found);
    m_particles_tree->Branch("seeds", &q.seeds);

    m_pairs_tree = new TTree("pairs", "Pairs of matched seeds of one window");
    auto& pr     = m_pair_row;
    m_pairs_tree->Branch("event", &pr.event);
    m_pairs_tree->Branch("window", &pr.window);
    m_pairs_tree->Branch("interaction_a", &pr.interaction_a);
    m_pairs_tree->Branch("interaction_b", &pr.interaction_b);
    m_pairs_tree->Branch("same_interaction", &pr.same_interaction);
    m_pairs_tree->Branch("dt", &pr.dt);
    m_pairs_tree->Branch("sigma", &pr.sigma);
    m_pairs_tree->Branch("dt_true", &pr.dt_true);
  }

  void seed_validation::claim_output(const std::string& path) {
    auto const key = normal_path(path);
    std::lock_guard<std::mutex> const lock(s_paths_mutex);
    if (!s_paths_in_use.insert(key).second) {
      UFW_ERROR("{}: the output file '{}' is already written by this or another instance of {}; give each instance its "
                "own output.root and output.summary.",
                s_name, path, s_name);
    }
    m_claimed_paths.push_back(key);
  }

  void seed_validation::run() {
    auto const& digits  = get<sand::tracker::digits>("digi");
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& seeds   = get<sand::tracker::seeds>("seeds");
    auto const& windows = get<sand::reco::timeranges>("timeranges");
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    auto const& table   = instance<sand::particle_table>();
    auto const& tree    = instance<sand::edep_reader>();
    auto& navigator     = *instance<sand::root_tgeomanager>().navigator();
    long const event    = static_cast<long>(ufw::context::current()->id());
    ++m_events;
    m_windows += static_cast<long>(windows.size());

    if (!m_session_ready) {
      m_session       = instance<sand::tracker::kalman::engine>().make_session();
      m_session_ready = true;
    }
    for (auto const& s : seeds) {
      auto const q = sand::tracker::kalman::seed_quality(s, hits, tracker, m_session);
      if (!q.ok()) {
        ++m_quality_failures;
        UFW_DEBUG("{}: event {}: {}", s_name, event, q.reason);
      }
    }

    auto const truth = mc::make_event_truth(tree, digits, geo, navigator, table);
    std::map<const void*, int> station_index;
    for (std::size_t k = 0; k < tracker.stations().size(); ++k) {
      station_index[tracker.stations()[k].get()] = static_cast<int>(k);
    }

    // Truth of each particle: primary, production, interaction of the top ancestor, reconstructable
    struct particle_info {
      const mc::particle_truth* truth{nullptr};
      bool primary{false};
      int interaction{-1};
      double p_production{val::s_nan};
      double theta_production{val::s_nan};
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
        // edep-sim sets the interaction number on the primaries only: that of the top ancestor
        auto top = tr;
        while (top->GetParentId() >= 0) {
          auto const up = tree.GetTrajectory(top->GetParentId());
          if (up == tree.end()) {
            break;
          }
          top = up;
        }
        pi.interaction = top->GetInteractionNumber();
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

    // Association and classes of the seeds
    std::vector<val::association> assoc;
    for (auto const& s : seeds) {
      std::vector<std::size_t> ds;
      for (auto const& key : s.hits) {
        std::size_t const k = key.get();
        if (k >= hits.size() || hits[k].digit() >= digits.size()) {
          UFW_ERROR("{}: a seed has the hit {}, which is not a hit of the {} digits of the context.", s_name, k,
                    digits.size());
        }
        ds.push_back(hits[k].digit());
      }
      std::sort(ds.begin(), ds.end());
      ds.erase(std::unique(ds.begin(), ds.end()), ds.end());
      assoc.push_back(val::associate(ds, truth.digits, m_min_purity));
    }
    auto const classes = val::classify(assoc);

    std::map<int, int> seeds_of; // matched seeds per particle
    std::vector<std::size_t> row_of(seeds.size());
    for (std::size_t i = 0; i < seeds.size(); ++i) {
      auto const& s = seeds[i];
      auto const& a = assoc[i];
      auto& r       = m_seed_row;
      r             = seed_row{};
      r.event       = event;
      r.index       = static_cast<int>(i);
      r.window      = static_cast<int>(s.window);
      r.hits        = static_cast<int>(a.hits);
      r.particle    = a.particle;
      r.owned       = static_cast<int>(a.owned);
      r.purity      = a.purity;
      r.seed_class  = static_cast<int>(classes[i]);
      r.views_min   = least_views(s, hits, tracker);
      r.z           = s.z;
      r.truth.fill(val::s_nan);
      r.residuals.fill(val::s_nan);
      r.pulls.fill(val::s_nan);
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        r.state[k] = s.state[k];
        r.sigma[k] = std::sqrt(s.cov(k, k));
      }
      r.chi2        = s.chi2;
      r.ndf         = s.ndf;
      auto const it = info.find(a.particle);
      if (it != info.end()) {
        auto const& pi    = it->second;
        r.pdg             = pi.truth->pdg;
        r.primary         = pi.primary;
        r.reconstructable = pi.reconstructable;
        r.interaction     = pi.interaction;
        if (classes[i] != val::track_class::fake) {
          ++seeds_of[a.particle];
          // The crossing of the seed plane closest in time to the seed; the seed plane is a wire plane
          constexpr double plane_tolerance = 1e-3; // mm: z of the same wire plane computed in two ways
          auto const* c                    = pi.truth->crossing_at(s.z, s.state[tt::T], plane_tolerance);
          if (c != nullptr) {
            auto const cmp   = val::compare_seed(s, *c, pi.truth->charge);
            r.truth          = {c->x, c->y, c->tx, c->ty, c->qop, c->t};
            r.residuals      = cmp.residuals;
            r.pulls          = cmp.pulls;
            r.p_true         = c->p;
            r.dp_over_p      = cmp.dp_over_p;
            r.charge_correct = cmp.charge_correct;
          }
        }
      }
      m_seeds_tree->Fill();
      row_of[i] = m_seed_rows.size();
      m_seed_rows.push_back(r);
    }

    // Pairs of matched seeds of one window
    std::map<std::size_t, std::set<int>> interactions_of_window;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
      auto const& ri = m_seed_rows[row_of[i]];
      if (ri.seed_class == static_cast<int>(val::track_class::fake)) {
        continue;
      }
      interactions_of_window[seeds[i].window].insert(ri.interaction);
      for (std::size_t j = i + 1; j < seeds.size(); ++j) {
        auto const& rj = m_seed_rows[row_of[j]];
        if (seeds[j].window != seeds[i].window || rj.seed_class == static_cast<int>(val::track_class::fake)) {
          continue;
        }
        auto& pr            = m_pair_row;
        pr                  = pair_row{};
        pr.event            = event;
        pr.window           = static_cast<int>(seeds[i].window);
        pr.interaction_a    = ri.interaction;
        pr.interaction_b    = rj.interaction;
        pr.same_interaction = ri.interaction == rj.interaction;
        pr.dt               = ri.state[tt::T] - rj.state[tt::T];
        pr.sigma            = std::hypot(ri.sigma[tt::T], rj.sigma[tt::T]);
        pr.dt_true          = ri.truth[tt::T] - rj.truth[tt::T];
        m_pairs_tree->Fill();
        m_pair_rows.push_back(pr);
      }
    }
    for (auto const& [w, ints] : interactions_of_window) {
      m_windows_two_interactions += ints.size() >= 2;
    }

    // Reconstructable particles
    for (auto const& [id, pi] : info) {
      if (!pi.reconstructable) {
        continue;
      }
      auto& q                  = m_particle_row;
      q                        = particle_row{};
      q.event                  = event;
      q.track_id               = id;
      q.pdg                    = pi.truth->pdg;
      q.primary                = pi.primary;
      q.interaction            = pi.interaction;
      q.hits                   = static_cast<int>(pi.truth->digits.size());
      q.n_stations_with_digits = static_cast<int>(pi.stations_with_digits.size());
      q.p_production           = pi.p_production;
      q.theta_production       = pi.theta_production;
      auto const n             = seeds_of.find(id);
      q.seeds                  = n == seeds_of.end() ? 0 : n->second;
      q.found                  = q.seeds > 0;
      m_efficiency_p->Fill(q.found, q.p_production);
      m_efficiency_theta->Fill(q.found, q.theta_production);
      m_particles_tree->Fill();
      m_particle_rows.push_back(q);
    }
  }

  void seed_validation::write_summary() {
    auto const name_of = [this](int pdg) {
      auto const it = m_names.find(pdg);
      return it != m_names.end() ? it->second : std::to_string(pdg);
    };
    ufw::json s   = ufw::json::object();
    s["label"]    = m_label;
    s["events"]   = m_events;
    s["windows"]  = m_windows;
    s["settings"] = {{"min_purity", m_min_purity},
                     {"min_hits", m_cut.min_hits},
                     {"min_stations_with_digits", m_cut.min_stations_with_digits}};

    // Seeds: matched, clones, fakes
    std::size_t matched = 0, clones = 0, fakes = 0;
    for (auto const& r : m_seed_rows) {
      matched += r.seed_class == static_cast<int>(val::track_class::matched);
      clones += r.seed_class == static_cast<int>(val::track_class::clone);
      fakes += r.seed_class == static_cast<int>(val::track_class::fake);
    }
    double const n_seeds = static_cast<double>(m_seed_rows.size());
    s["seeds"]           = {{"seeds", m_seed_rows.size()},
                            {"primary_matches", matched},
                            {"clones", clones},
                            {"fakes", fakes},
                            {"quality_failures", m_quality_failures},
                            {"fake_rate", m_seed_rows.empty() ? val::s_nan : fakes / n_seeds},
                            {"per_event", m_events > 0 ? n_seeds / static_cast<double>(m_events) : val::s_nan}};

    // Efficiency and seeds per particle
    auto const efficiency = [](const std::vector<const particle_row*>& rows) {
      std::size_t found = 0;
      std::vector<double> per;
      for (auto const* q : rows) {
        found += q->found;
        per.push_back(q->seeds);
      }
      ufw::json j     = {{"particles", rows.size()}, {"found", found}};
      j["efficiency"] = rows.empty() ? val::s_nan : static_cast<double>(found) / static_cast<double>(rows.size());
      double sum      = 0.;
      for (double x : per) {
        sum += x;
      }
      j["seeds_per_particle_mean"]   = rows.empty() ? val::s_nan : sum / static_cast<double>(rows.size());
      j["seeds_per_particle_median"] = val::quantile(per, 0.5);
      return j;
    };
    std::map<std::string, std::vector<const particle_row*>> groups;
    std::vector<std::vector<const particle_row*>> by_p(s_p_edges.size()), by_theta(s_theta_edges.size());
    for (auto const& q : m_particle_rows) {
      groups["all"].push_back(&q);
      groups[q.primary ? "primary" : "secondary"].push_back(&q);
      groups[name_of(q.pdg)].push_back(&q);
      groups[name_of(q.pdg) + (q.primary ? "/primary" : "/secondary")].push_back(&q);
      int const bp = bin_of(s_p_edges, q.p_production);
      int const bt = bin_of(s_theta_edges, q.theta_production);
      if (bp >= 0) {
        by_p[static_cast<std::size_t>(bp)].push_back(&q);
      }
      if (bt >= 0) {
        by_theta[static_cast<std::size_t>(bt)].push_back(&q);
      }
    }
    ufw::json eff = ufw::json::object();
    for (auto const& [name, rows] : groups) {
      eff[name] = efficiency(rows);
    }
    auto const binned = [&](const std::vector<double>& edges,
                            const std::vector<std::vector<const particle_row*>>& bins) {
      ufw::json a = ufw::json::array();
      for (std::size_t k = 0; k < edges.size(); ++k) {
        ufw::json j = efficiency(bins[k]);
        j["min"]    = edges[k];
        j["max"]    = k + 1 < edges.size() ? edges[k + 1] : val::s_nan;
        a.push_back(j);
      }
      return a;
    };
    s["efficiency"]                 = eff;
    s["efficiency_versus_momentum"] = binned(s_p_edges, by_p);
    s["efficiency_versus_theta"]    = binned(s_theta_edges, by_theta);

    // Matched seeds: residuals, pulls, dp/p, charge, versus the true momentum on the seed plane
    auto const quality = [](const std::vector<const seed_row*>& rows) {
      ufw::json j = ufw::json::object();
      std::array<std::vector<double>, tt::state_size> res, pull;
      std::vector<double> dp;
      std::size_t charge = 0, with_truth = 0;
      for (auto const* r : rows) {
        if (!std::isfinite(r->truth[tt::T])) {
          continue;
        }
        ++with_truth;
        charge += r->charge_correct;
        dp.push_back(r->dp_over_p);
        for (std::size_t k = 0; k < tt::state_size; ++k) {
          res[k].push_back(r->residuals[k]);
          pull[k].push_back(r->pulls[k]);
        }
      }
      j["seeds"]          = rows.size();
      j["with_truth"]     = with_truth;
      j["charge_correct"] = with_truth > 0 ? static_cast<double>(charge) / static_cast<double>(with_truth) : val::s_nan;
      j["dp_over_p"]      = sample_summary(dp);
      // Reporting thresholds: each is part of the definition of its key, whose name carries the value
      j["dp_over_p_within_20"] = fraction_within(dp, 0.2);
      j["t_within_2"]          = fraction_within(res[tt::T], 2.);
      j["t_within_5"]          = fraction_within(res[tt::T], 5.);
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["residual_" + std::string(s_par_names[k])] = sample_summary(res[k]);
        j["pull_" + std::string(s_par_names[k])]     = sample_summary(pull[k]);
      }
      return j;
    };
    std::map<std::string, std::vector<const seed_row*>> mgroups;
    std::vector<std::vector<const seed_row*>> mby_p(s_p_edges.size());
    for (auto const& r : m_seed_rows) {
      if (r.seed_class == static_cast<int>(val::track_class::fake)) {
        continue;
      }
      mgroups["all"].push_back(&r);
      mgroups[r.views_min >= 3 ? "three_views" : "two_views"].push_back(&r);
      mgroups[name_of(r.pdg)].push_back(&r);
      int const bp = bin_of(s_p_edges, r.p_true);
      if (bp >= 0) {
        mby_p[static_cast<std::size_t>(bp)].push_back(&r);
      }
    }
    ufw::json mq = ufw::json::object();
    for (auto const& [name, rows] : mgroups) {
      mq[name] = quality(rows);
    }
    s["matched"] = mq;
    ufw::json qp = ufw::json::array();
    for (std::size_t k = 0; k < s_p_edges.size(); ++k) {
      ufw::json j = quality(mby_p[k]);
      j["min"]    = s_p_edges[k];
      j["max"]    = k + 1 < s_p_edges.size() ? s_p_edges[k + 1] : val::s_nan;
      qp.push_back(j);
    }
    s["matched_versus_momentum"] = qp;

    // Pairs of seeds in one window
    auto const pairs = [](const std::vector<const pair_row*>& rows) {
      std::vector<double> dt, sig, signif, dtt;
      for (auto const* p : rows) {
        dt.push_back(std::abs(p->dt));
        sig.push_back(p->sigma);
        signif.push_back(p->sigma > 0. ? std::abs(p->dt) / p->sigma : val::s_nan);
        dtt.push_back(std::abs(p->dt_true));
      }
      ufw::json j               = {{"pairs", rows.size()}};
      j["abs_dt_median"]        = val::quantile(dt, 0.5);
      j["abs_dt_true_median"]   = val::quantile(dtt, 0.5);
      j["sigma_median"]         = val::quantile(sig, 0.5);
      j["significance_median"]  = val::quantile(signif, 0.5);
      // Reporting thresholds of 3 and 5 sigma: part of the definition of the keys
      j["significance_above_3"] = signif.empty() ? val::s_nan : 1. - fraction_within(signif, 3.);
      j["significance_above_5"] = signif.empty() ? val::s_nan : 1. - fraction_within(signif, 5.);
      return j;
    };
    std::vector<const pair_row*> same, different;
    for (auto const& p : m_pair_rows) {
      (p.same_interaction ? same : different).push_back(&p);
    }
    s["windows_with_two_interactions"] = m_windows_two_interactions;
    s["pairs_same_interaction"]        = pairs(same);
    s["pairs_different_interactions"]  = pairs(different);

    nan_to_null(s);
    m_summary << s.dump(1) << '\n';
    m_summary.close();
  }

  seed_validation::~seed_validation() {
    // The end of the job. No exception may leave a destructor: failures are logged as errors.
    if (m_summary.is_open()) {
      try {
        write_summary();
        if (m_summary.fail()) {
          log_write_failure("summary", m_summary_path, "the stream failed");
        } else {
          UFW_INFO("{}: {} events, {} seeds, {} reconstructable particles; summary in {}.", s_name, m_events,
                   m_seed_rows.size(), m_particle_rows.size(), m_summary_path);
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

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::seed_validation)
