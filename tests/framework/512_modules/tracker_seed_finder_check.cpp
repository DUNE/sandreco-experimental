#include <geoinfo/geoinfo.hpp>
#include <particle_table/particle_table.hpp>
#include <tracker/wire_hit.h>
#include <tracker/seed.h>
#include <tracker/spill_slice.h>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_kalman/tracker_kalman.hpp>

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

  using sand::tracker::state;

  /**
   * Checks the seeds of sand::tracker::seed_finder against the hits and the slices of their context, without its
   * algorithm:
   * - each seed has a valid slice; its hits are sorted, distinct, and all in that slice;
   * - it has a finite seed plane z and the direction +1;
   * - its state is finite, its time within `time_tolerance` of its slice, its q/p below 1 / `min_momentum`;
   * - its covariance is finite and positive definite;
   * - ndf >= 1 and ndf = hits - 6; chi2 is that of the state propagated to the wires as a pion, and chi2 / ndf is at
   *   most `max_chi2_ndf`;
   * - the seeds are ordered by slice, then by chi2 / ndf;
   * - with `min_seeds`, a list, context k has at least min_seeds[k] seeds (a context whose hits make no seed, as a
   *   shower, is allowed with 0).
   * The seeds are written to `csv` (mode "write") or compared bit for bit with it (mode "compare": the same chain run
   * again, or the seeds read back from a file, must give the same seeds). The test fails in "compare" mode if the csv
   * has no seed, so that a lost product cannot pass.
   *
   * The cuts `time_tolerance` [ns], `min_momentum` [MeV] and `max_chi2_ndf` are keys of the check, with the values
   * of sand::tracker::seed_finder in the job. Configuration: these three keys; `min_seeds`
   * (optional, one number per context); `csv`, relative to the basepath; `mode`, "write" or "compare".
   */
  class tracker_seed_finder_check : public ufw::process {
   public:
    tracker_seed_finder_check()
      : process({{"hits", "sand::tracker::tracker_hits"},
                 {"slices", "sand::tracker::spill_slices"},
                 {"seeds", "sand::tracker::seeds"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      // The cuts of the job: the values of sand::tracker::seed_finder
      m_tolerance    = cfg.at("time_tolerance").get<double>();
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
    /// One line per seed: context, seed, slice, z, state, variances, chi2, ndf, direction and hits
    static std::string line(std::size_t ctx, std::size_t i, const sand::tracker::seed& s);

    /// The chi2 of the wires for the state of a seed, with the time of a signal from the side on which it passes
    double chi2_of(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits);

    /// The chi2 is summed in another order than in the seed finder
    static constexpr double s_rounding = 1e-6;

    /// (context, seed) -> line of the write run
    const std::map<std::pair<std::size_t, std::size_t>, std::string>& reference() const;

    double m_tolerance{0.};
    double m_min_momentum{0.};
    double m_max_chi2_ndf{0.};
    std::vector<std::size_t> m_min_seeds;
    std::string m_csv;
    std::string m_mode;
  };

  std::string tracker_seed_finder_check::line(std::size_t ctx, std::size_t i, const sand::tracker::seed& s) {
    std::string l = fmt::format("{},{},{},{:.17g}", ctx, i, s.slice, s.state.z);
    for (auto x : s.state.par) {
      l += fmt::format(",{:.17g}", x);
    }
    for (unsigned int k = 0; k < state::s_dim; ++k) {
      l += fmt::format(",{:.17g}", s.state.cov(k, k));
    }
    l += fmt::format(",{:.17g},{},{}", s.chi2, s.ndf, sign(s.state.motion));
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

  double tracker_seed_finder_check::chi2_of(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits) {
    auto const& kalman   = instance<sand::tracker::tracker_kalman>();
    auto const& material = kalman.propagation().material;
    auto const& pion     = instance<sand::particle_table>().at(211);
    double chi2          = 0.;
    for (auto const& key : s.hits) {
      auto const& hit      = hits[key.get()];
      auto const& wire     = instance<sand::geoinfo>().tracker().wire_at(hit.channel());
      double const lengths = material.radiation_lengths(s.state.position(), s.state.direction(), wire.z());
      auto const at_wire   = kalman.propagate_to_plane(s.state, wire.z(), pion, lengths);
      UFW_ASSERT(at_wire, "The state of a seed cannot be propagated to the wire of hit {}.", key.get());
      int const side        = sand::tracker::kalman::wire_side(at_wire->state, wire);
      double const residual = hit.tdc() - kalman.expected_tdc(at_wire->state, wire, side).value;
      double const sigma    = instance<sand::tracker::tracker_calibration>().at(wire).time_resolution;
      chi2 += residual * residual / (sigma * sigma);
    }
    return chi2;
  }

  void tracker_seed_finder_check::run() {
    auto const ctx     = ufw::context::current()->id();
    auto const& hits   = get<sand::tracker::tracker_hits>("hits");
    auto const& slices = get<sand::tracker::spill_slices>("slices");
    auto const& seeds  = get<sand::tracker::seeds>("seeds");

    std::vector<std::string> lines;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
      auto const& s = seeds[i];
      UFW_ASSERT(s.slice < slices.size(), "Context {}: seed {} has slice {} of {}.", ctx, i, s.slice, slices.size());
      std::set<std::size_t> in_slice;
      for (auto const& k : slices[s.slice].hits) {
        in_slice.insert(k.get());
      }
      UFW_ASSERT(!s.hits.empty(), "Context {}: seed {} has no hit.", ctx, i);
      for (std::size_t h = 0; h < s.hits.size(); ++h) {
        UFW_ASSERT(h == 0 || s.hits[h - 1].get() < s.hits[h].get(), "Context {}: the hits of seed {} are not sorted.",
                   ctx, i);
        UFW_ASSERT(in_slice.count(s.hits[h].get()) == 1, "Context {}: hit {} of seed {} is not in slice {}.", ctx,
                   s.hits[h].get(), i, s.slice);
      }
      UFW_ASSERT(std::isfinite(s.state.z) && s.state.motion == sand::tracker::z_direction::downstream,
                 "Context {}: seed {} has plane {} direction {}.", ctx, i, s.state.z, sign(s.state.motion));
      for (auto x : s.state.par) {
        UFW_ASSERT(std::isfinite(x), "Context {}: seed {} has a state that is not finite.", ctx, i);
      }
      for (unsigned int a = 0; a < state::s_dim; ++a) {
        for (unsigned int b = 0; b <= a; ++b) {
          UFW_ASSERT(std::isfinite(s.state.cov(a, b)), "Context {}: seed {} has a covariance that is not finite.", ctx,
                     i);
        }
      }
      auto inverse = s.state.cov;
      UFW_ASSERT(inverse.InvertChol(), "Context {}: seed {} has a covariance that is not positive definite.", ctx, i);
      auto const& w  = slices[s.slice].interval;
      double const t = s.state.t();
      UFW_ASSERT(t >= w.earliest() - m_tolerance && t <= w.latest() + m_tolerance,
                 "Context {}: seed {} has time {} outside slice {}.", ctx, i, t, w);
      UFW_ASSERT(std::abs(s.state.qop()) * m_min_momentum <= 1., "Context {}: seed {} has q/p {}.", ctx, i,
                 s.state.qop());
      UFW_ASSERT(s.ndf >= 1 && s.hits.size() == static_cast<std::size_t>(s.ndf) + state::s_dim,
                 "Context {}: seed {} has ndf {} with {} hits.", ctx, i, s.ndf, s.hits.size());
      double const chi2 = chi2_of(s, hits);
      UFW_ASSERT(std::abs(chi2 - s.chi2) <= s_rounding * (1. + chi2),
                 "Context {}: seed {} stores chi2 {}, its state gives {}.", ctx, i, s.chi2, chi2);
      UFW_ASSERT(i == 0 || seeds[i - 1].slice < s.slice
                     || (seeds[i - 1].slice == s.slice && seeds[i - 1].chi2 / seeds[i - 1].ndf <= s.chi2 / s.ndf),
                 "Context {}: seed {} is not in order.", ctx, i);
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
    UFW_INFO("Context {}: {} hits in {} slices, {} seeds checked.", ctx, hits.size(), slices.size(), seeds.size());
    for (auto const& l : lines) {
      UFW_INFO("  seed {}", l);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_seed_finder_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_seed_finder_check)
