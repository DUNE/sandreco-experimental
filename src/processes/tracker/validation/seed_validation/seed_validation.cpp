#include "seed_validation.hpp"
#include "seed_validation_internal.hpp"

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/engine.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>
#include <seeding/seed_fit_interface.hpp>
#include <validation/comparison.hpp>
#include <validation/statistics.hpp>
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
#include <map>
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
   * (library sand_tracker_validation, docs/tracker/validation.md, section "Seeds"):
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
   * - the seeds whose sand::tracker::seeding::seed_quality(), recomputed with a session of the engine, fails (its
   *   status is not ok): a seeder drops them, so the count is 0 for a seeder that keeps the contract of the seeds.
   *
   * For validation only: it reads the truth library sand_tracker_mc_truth (ctest mc_truth_boundary).
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code. A missing key throws the exception of ufw::json::at(),
   * to which ufw adds the name of the task; a value of the wrong type or out of its range throws std::invalid_argument
   * with a message that names the module and the key. The reference values are those of the studies, with their
   * justification; a job or a test may set other values for its scenario (docs/tracker/configuration.md).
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

    using sand::tracker::seed_validation_internal::s_par_names;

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



    /**
     * The least number of views over the stations of the hits of a seed: the distinct views
     * (sand::geoinfo::tracker_info::views()) of the wires of its hits in each station. The seed does not
     * keep its station points; this recomputes their views from its hits, which for sand::tracker::seed_finder are the
     * wires of the groups of its points.
     */
    int least_views(const seed& s, const tracker_hits& hits, const sand::geoinfo::tracker_info& tracker) {
      std::map<std::size_t, std::set<std::size_t>> views; // per station along z, the indexes of its views
      for (auto const& key : s.hits) {
        auto const& p = tracker.place(tracker.wire_at(hits[key.get()].channel()));
        views[p.station_index].insert(p.view_index);
      }
      int least = 0;
      for (auto const& [station, v] : views) {
        least = least == 0 ? static_cast<int>(v.size()) : std::min(least, static_cast<int>(v.size()));
      }
      return least;
    }

  } // namespace

  void seed_validation::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read, the ranges once
    // all the keys are read, so that a key left out of the reading fails them with its value not set
    m_min_purity   = number(cfg.at("min_purity"), "min_purity");
    m_cut.min_hits = count(cfg.at("reconstructable").at("min_hits"), "reconstructable.min_hits");
    m_cut.min_stations_with_digits =
        count(cfg.at("reconstructable").at("min_stations_with_digits"), "reconstructable.min_stations_with_digits");
    m_label        = text(cfg.at("label"), "label");
    m_root_path    = text(cfg.at("output").at("root"), "output.root");
    m_summary_path = text(cfg.at("output").at("summary"), "output.summary");
    check_common(m_min_purity, m_cut, m_root_path, m_summary_path);

    m_claims.claim(s_name, m_root_path);
    m_claims.claim(s_name, m_summary_path);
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

  void seed_validation::book() {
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
      auto const q = sand::tracker::seeding::seed_quality(s, hits, tracker, m_session);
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
          auto const* c = pi.truth->crossing_at(s.z, s.state[tt::T]);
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

  seed_validation::~seed_validation() {
    // The end of the job. No exception may leave a destructor: failures are logged as errors.
    if (m_summary.is_open()) {
      try {
        write_summary();
        if (m_summary.fail()) {
          val::log_write_failure(s_name, "summary", m_summary_path, "the stream failed");
        } else {
          UFW_INFO("{}: {} events, {} seeds, {} reconstructable particles; summary in {}.", s_name, m_events,
                   m_seed_rows.size(), m_particle_rows.size(), m_summary_path);
        }
      } catch (const std::exception& e) {
        val::log_write_failure(s_name, "summary", m_summary_path, e.what());
      } catch (...) {
        val::log_write_failure(s_name, "summary", m_summary_path, "unknown exception");
      }
    }
    if (m_file) {
      val::close_root_file(s_name, *m_file, m_root_path);
    }
    // m_claims frees the output paths
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::seed_validation)
