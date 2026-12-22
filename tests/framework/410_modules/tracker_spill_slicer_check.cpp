#include <common/timerange.h>
#include <tracker/wire_hit.h>
#include <time_windows/time_windows.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the windows of sand::tracker::spill_slicer against the store of tracker hits, without its algorithm:
   * - the windows are ordered and disjoint, and every hit is in exactly one of them (sand::tracker::hits_per_window());
   * - each window is [the smallest start, the smallest double above the largest end) of the intervals of its hits,
   *   and its best is the median of their best times;
   * - inside a window, each hit in time order starts at most `margin` after the largest end of the hits before it;
   *   between two windows the gap is larger than `margin`;
   * - with `windows`, each context with hits has that number of windows.
   * The windows are written to `csv` (mode "write") or compared bit for bit with it (mode "compare": the same chain
   * run again must give the same windows). The test fails in "compare" mode if the csv has no window, so that a lost
   * product cannot pass.
   *
   * Configuration: `margin` [ns], the one of the slicer; `windows` (optional); `csv`, relative to the basepath;
   * `mode`, "write" or "compare".
   */
  class tracker_spill_slicer_check : public ufw::process {
   public:
    tracker_spill_slicer_check()
      : process({{"hits", "sand::tracker::tracker_hits"}, {"timeranges", "sand::reco::timeranges"}}, {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_margin  = cfg.at("margin");
      m_windows = cfg.contains("windows") ? cfg.at("windows").get<long long>() : -1;
      m_csv     = cfg.at("csv").get<std::string>();
      m_mode    = cfg.at("mode").get<std::string>();
      UFW_ASSERT(m_mode == "write" || m_mode == "compare", "The mode must be 'write' or 'compare', not '{}'.", m_mode);
    }

    void run() override;

   private:
    /// One line per window: context, window, then earliest, best, latest and the number of hits
    static std::string line(std::size_t ctx, std::size_t i, const reco::timerange& w, std::size_t n) {
      return fmt::format("{},{},{:.17g},{:.17g},{:.17g},{}", ctx, i, w.earliest(), w.best(), w.latest(), n);
    }

    /// (context, window) -> line of the write run
    const std::map<std::pair<std::size_t, std::size_t>, std::string>& reference() const;

    double m_margin{0.};
    long long m_windows{-1};
    std::string m_csv;
    std::string m_mode;
  };

  const std::map<std::pair<std::size_t, std::size_t>, std::string>& tracker_spill_slicer_check::reference() const {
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
      UFW_ASSERT(!r.empty(), "The csv {} must contain at least one window.", file.string());
      return r;
    }();
    return ref;
  }

  void tracker_spill_slicer_check::run() {
    auto const ctx      = ufw::context::current()->id();
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& windows = get<reco::timeranges>("timeranges");
    auto const keys     = sand::tracker::hits_per_window(hits, windows);

    std::vector<int> seen(hits.size(), 0);
    double previous_end = -std::numeric_limits<double>::infinity();
    std::vector<std::string> lines;
    for (std::size_t i = 0; i < windows.size(); ++i) {
      auto const& w = windows[i];
      UFW_ASSERT(!keys[i].empty(), "Context {}: window {} has no hit.", ctx, i);
      std::vector<reco::timerange> t;
      for (auto const& k : keys[i]) {
        ++seen.at(k.get());
        t.push_back(hits.at(k.get()).crossing_interval());
      }
      std::sort(t.begin(), t.end(),
                [](const reco::timerange& a, const reco::timerange& b) { return a.earliest() < b.earliest(); });
      double end = t.front().latest();
      for (std::size_t j = 1; j < t.size(); ++j) {
        UFW_ASSERT(t[j].earliest() - end <= m_margin, "Context {}: window {} has a gap larger than the margin.", ctx,
                   i);
        end = std::max(end, t[j].latest());
      }
      UFW_ASSERT(t.front().earliest() - previous_end > m_margin,
                 "Context {}: window {} starts within the margin of the previous one.", ctx, i);
      previous_end = end;
      std::vector<double> best;
      for (auto const& x : t) {
        best.push_back(x.best());
      }
      std::sort(best.begin(), best.end());
      auto const n      = best.size();
      double const med  = n % 2 ? best[n / 2] : best[n / 2 - 1] + (best[n / 2] - best[n / 2 - 1]) * 0.5;
      double const upto = std::nextafter(end, std::numeric_limits<double>::infinity());
      UFW_ASSERT(w.earliest() == t.front().earliest() && w.latest() == upto && w.best() == med,
                 "Context {}: window {} is {}, the hits give {:.17g} [{:.17g}, {:.17g}).", ctx, i, w, med,
                 t.front().earliest(), upto);
      lines.push_back(line(ctx, i, w, n));
    }
    for (std::size_t h = 0; h < seen.size(); ++h) {
      UFW_ASSERT(seen[h] == 1, "Context {}: hit {} is in {} windows.", ctx, h, seen[h]);
    }
    if (m_windows >= 0 && !hits.empty()) {
      UFW_ASSERT(windows.size() == static_cast<std::size_t>(m_windows), "Context {}: {} windows, {} expected.", ctx,
                 windows.size(), m_windows);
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
        UFW_ASSERT(it != ref.end() && it->second == lines[i], "Context {}: window {} differs from the write run: {}",
                   ctx, i, lines[i]);
      }
      UFW_ASSERT(ref.count(std::make_pair(ctx, lines.size())) == 0, "Context {}: the write run had more windows.", ctx);
    }
    UFW_INFO("Context {}: {} hits in {} windows checked.", ctx, hits.size(), windows.size());
    for (auto const& l : lines) {
      UFW_INFO("  window {}", l);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_spill_slicer_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_spill_slicer_check)
