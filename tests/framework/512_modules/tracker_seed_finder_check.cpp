#include <common/timerange.h>
#include <geoinfo/geoinfo.hpp>
#include <kalman_engine/engine.hpp>
#include <kalman_engine/kalman/session.hpp>
#include <seeding/seed_fit_interface.hpp>
#include <tracker/wire_hit.h>
#include <tracker/seed.h>
#include <time_windows/time_windows.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace sand::test {

  /**
   * Checks the seeds of sand::tracker::seed_finder against the hits and the windows of their context, without its
   * algorithm:
   * - each seed has a valid window; its hits are sorted, distinct, and all in that window
   *   (sand::tracker::hits_per_window());
   * - it has a finite seed plane z and the direction +1;
   * - its state is finite, its time within `window_tolerance` of its window, its q/p below 1 / `min_momentum`;
   * - its covariance is diagonal, with positive finite variances;
   * - the contract of the quality (sand::tracker::seed): ndf >= 1, ndf = hits - 6, and chi2 and ndf equal, bit for
   *   bit, to sand::tracker::seeding::seed_quality() recomputed here with a session of the engine, whose status is
   *   ok (a seeder drops the seeds whose quality fails); chi2 / ndf is at most `max_chi2_ndf`. Every seeder must
   *   pass this check in its module tests;
   * - with `min_seeds`, a list, context k has at least min_seeds[k] seeds (a context whose hits make no seed, as a
   *   shower, is allowed with 0).
   * The seeds are written to `csv` (mode "write") or compared bit for bit with it (mode "compare": the same chain run
   * again, or the seeds read back from a file, must give the same seeds). The test fails in "compare" mode if the csv
   * has no seed, so that a lost product cannot pass.
   *
   * The cuts `window_tolerance` [ns], `min_momentum` [MeV] and `max_chi2_ndf` are keys of the check, with the values
   * of the global sand::tracker::seeding::seed_builder of the job. Configuration: these three keys; `min_seeds`
   * (optional, one number per context); `csv`, relative to the basepath; `mode`, "write" or "compare".
   */
  class tracker_seed_finder_check : public ufw::process {
   public:
    tracker_seed_finder_check()
      : process({{"hits", "sand::tracker::tracker_hits"},
                 {"timeranges", "sand::reco::timeranges"},
                 {"seeds", "sand::tracker::seeds"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      // The cuts of the seed building of the job: the values of the global sand::tracker::seeding::seed_builder
      m_tolerance    = cfg.at("window_tolerance").get<double>();
      m_min_momentum = cfg.at("min_momentum").get<double>();
      m_max_chi2_ndf = cfg.at("max_chi2_ndf").get<double>();
      if (cfg.contains("min_seeds")) {
        m_min_seeds = cfg.at("min_seeds").get<std::vector<std::size_t>>();
      }
      m_csv  = cfg.at("csv").get<std::string>();
      m_mode = cfg.at("mode").get<std::string>();
      UFW_ASSERT(m_mode == "write" || m_mode == "compare", "The mode must be 'write' or 'compare', not '{}'.", m_mode);
    }

    void run() override;

   private:
    /// One line per seed: context, seed, window, z, state, variances, chi2, ndf, direction and hits
    static std::string line(std::size_t ctx, std::size_t i, const sand::tracker::seed& s);

    /// (context, seed) -> line of the write run
    const std::map<std::pair<std::size_t, std::size_t>, std::string>& reference() const;

    sand::tracker::kalman::session m_session; ///< For seed_quality(), from the engine of the job
    bool m_bound{false};                      ///< Whether m_session is made
    double m_tolerance{0.};
    double m_min_momentum{0.};
    double m_max_chi2_ndf{0.};
    std::vector<std::size_t> m_min_seeds;
    std::string m_csv;
    std::string m_mode;
  };

  std::string tracker_seed_finder_check::line(std::size_t ctx, std::size_t i, const sand::tracker::seed& s) {
    using tt      = sand::tracker::track;
    std::string l = fmt::format("{},{},{},{:.17g}", ctx, i, s.window, s.z);
    for (auto x : s.state) {
      l += fmt::format(",{:.17g}", x);
    }
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      l += fmt::format(",{:.17g}", s.cov(k, k));
    }
    l += fmt::format(",{:.17g},{},{}", s.chi2, s.ndf, s.z_direction);
    l += ",hits";
    for (auto const& h : s.hits) {
      l += fmt::format(";{}", h.get());
    }
    return l;
  }

  const std::map<std::pair<std::size_t, std::size_t>, std::string>& tracker_seed_finder_check::reference() const {
    static const auto ref = [this] {
      std::map<std::pair<std::size_t, std::size_t>, std::string> r;
      auto const file = ufw::config::expand_path(m_csv, ufw::config::io::read | ufw::config::io::file);
      std::ifstream in(file);
      UFW_ASSERT(in, "The csv file {} of the write run must be readable.", file.string());
      std::string l;
      while (std::getline(in, l)) {
        auto const a = l.find(',');
        auto const b = l.find(',', a + 1);
        UFW_ASSERT(b != std::string::npos, "Malformed csv line '{}'.", l);
        auto const key = std::make_pair(std::stoull(l.substr(0, a)), std::stoull(l.substr(a + 1, b - a - 1)));
        UFW_ASSERT(r.emplace(key, l).second, "Duplicate csv line '{}'.", l);
      }
      UFW_ASSERT(!r.empty(), "The csv {} must contain at least one seed.", file.string());
      return r;
    }();
    return ref;
  }

  void tracker_seed_finder_check::run() {
    using tt            = sand::tracker::track;
    auto const ctx      = ufw::context::current()->id();
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& windows = get<reco::timeranges>("timeranges");
    auto const& seeds   = get<sand::tracker::seeds>("seeds");
    auto const keys     = sand::tracker::hits_per_window(hits, windows);
    auto const& tracker = instance<sand::geoinfo>().tracker();
    if (!m_bound) {
      m_session = instance<sand::tracker::kalman::engine>().make_session();
      m_bound   = true;
    }

    std::vector<std::string> lines;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
      auto const& s = seeds[i];
      UFW_ASSERT(s.window < windows.size(), "Context {}: seed {} has window {} of {}.", ctx, i, s.window,
                 windows.size());
      std::set<std::size_t> in_window;
      for (auto const& k : keys[s.window]) {
        in_window.insert(k.get());
      }
      UFW_ASSERT(!s.hits.empty(), "Context {}: seed {} has no hit.", ctx, i);
      for (std::size_t h = 0; h < s.hits.size(); ++h) {
        UFW_ASSERT(h == 0 || s.hits[h - 1].get() < s.hits[h].get(), "Context {}: the hits of seed {} are not sorted.",
                   ctx, i);
        UFW_ASSERT(in_window.count(s.hits[h].get()) == 1, "Context {}: hit {} of seed {} is not in window {}.", ctx,
                   s.hits[h].get(), i, s.window);
      }
      UFW_ASSERT(std::isfinite(s.z) && s.z_direction == +1, "Context {}: seed {} has plane {} direction {}.", ctx, i,
                 s.z, s.z_direction);
      for (auto x : s.state) {
        UFW_ASSERT(std::isfinite(x), "Context {}: seed {} has a state that is not finite.", ctx, i);
      }
      for (std::size_t a = 0; a < tt::state_size; ++a) {
        for (std::size_t b = 0; b <= a; ++b) {
          auto const c = s.cov(a, b);
          UFW_ASSERT(a == b ? (std::isfinite(c) && c > 0.) : c == 0.,
                     "Context {}: seed {} has covariance {} at ({}, {}).", ctx, i, c, a, b);
        }
      }
      auto const& w  = windows[s.window];
      double const t = s.state[tt::T];
      UFW_ASSERT(t >= w.earliest() - m_tolerance && t < w.latest() + m_tolerance,
                 "Context {}: seed {} has time {} outside window {}.", ctx, i, t, w);
      UFW_ASSERT(std::abs(s.state[tt::QOP]) * m_min_momentum <= 1., "Context {}: seed {} has q/p {}.", ctx, i,
                 s.state[tt::QOP]);
      // The contract of the quality: ndf >= 1 and the values of seed_quality(), bit for bit
      UFW_ASSERT(s.ndf >= 1 && s.hits.size() == static_cast<std::size_t>(s.ndf) + sand::tracker::kalman::s_dim,
                 "Context {}: seed {} has ndf {} with {} hits.", ctx, i, s.ndf, s.hits.size());
      auto const q = sand::tracker::seeding::seed_quality(s, hits, tracker, m_session);
      UFW_ASSERT(q.ok(), "Context {}: seed_quality fails on stored seed {}: {}", ctx, i, q.reason);
      UFW_ASSERT(q.chi2 == s.chi2 && q.ndf == s.ndf,
                 "Context {}: seed {} stores chi2 {} ndf {}, seed_quality gives chi2 {} ndf {}.", ctx, i, s.chi2, s.ndf,
                 q.chi2, q.ndf);
      UFW_ASSERT(s.chi2 >= 0. && s.chi2 <= m_max_chi2_ndf * s.ndf,
                 "Context {}: seed {} has chi2 {} for {} degrees of freedom.", ctx, i, s.chi2, s.ndf);
      lines.push_back(line(ctx, i, s));
    }
    if (ctx < m_min_seeds.size()) {
      UFW_ASSERT(seeds.size() >= m_min_seeds[ctx], "Context {}: {} seeds, at least {} expected.", ctx, seeds.size(),
                 m_min_seeds[ctx]);
    }

    if (m_mode == "write") {
      auto const file = ufw::config::expand_path(m_csv, ufw::config::io::write | ufw::config::io::file);
      std::ofstream out(file, ctx == 0 ? std::ios::trunc : std::ios::app);
      UFW_ASSERT(out, "The csv file {} could not be opened for writing.", file.string());
      for (auto const& l : lines) {
        out << l << '\n';
      }
    } else {
      auto const& ref = reference();
      for (std::size_t i = 0; i < lines.size(); ++i) {
        auto const it = ref.find(std::make_pair(ctx, i));
        UFW_ASSERT(it != ref.end() && it->second == lines[i], "Context {}: seed {} differs from the write run: {}", ctx,
                   i, lines[i]);
      }
      UFW_ASSERT(ref.count(std::make_pair(ctx, lines.size())) == 0, "Context {}: the write run had more seeds.", ctx);
    }
    UFW_INFO("Context {}: {} hits in {} windows, {} seeds checked.", ctx, hits.size(), windows.size(), seeds.size());
    for (auto const& l : lines) {
      UFW_INFO("  seed {}", l);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_seed_finder_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_seed_finder_check)
