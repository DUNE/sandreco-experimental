#include <tracker/spill_slice.h>
#include <tracker/wire_hit.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the slices of sand::tracker::spill_slicer against the store of tracker hits, without its algorithm:
   * - the slices are ordered, none is empty, and every hit is in exactly one of them;
   * - the interval of a slice goes from the start of its first hit to the largest end of its hits, and its best time
   *   is the middle;
   * - the hits of a slice are in the order of their starts, equal starts by position in the store; each one starts at
   *   most `margin` after the largest end of the hits before it, and between two slices the gap is larger;
   * - with `slices`, each context with hits has that number of slices.
   * The slices are written to `csv` (mode "write") or compared bit for bit with it (mode "compare": the same chain
   * run again must give the same slices). The test fails in "compare" mode if the csv has no slice, so that a lost
   * product cannot pass.
   *
   * Configuration: `margin` [ns], the one of the slicer; `slices` (optional); `csv`, relative to the basepath;
   * `mode`, "write" or "compare".
   */
  class tracker_spill_slicer_check : public ufw::process {
   public:
    tracker_spill_slicer_check()
      : process({{"hits", "sand::tracker::tracker_hits"}, {"slices", "sand::tracker::spill_slices"}}, {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_margin  = cfg.at("margin");
      m_slices  = cfg.contains("slices") ? cfg.at("slices").get<long long>() : -1;
      m_csv     = cfg.at("csv").get<std::string>();
      m_mode    = cfg.at("mode").get<std::string>();
      UFW_ASSERT(m_mode == "write" || m_mode == "compare", "The mode must be 'write' or 'compare', not '{}'.", m_mode);
    }

    void run() override;

   private:
    /// The checks of one slice alone; `where` names it in the messages
    void check_slice(const std::string& where, const sand::tracker::tracker_hits& hits,
                     const sand::tracker::spill_slice& slice) const;

    /// One line per slice: context, slice, then earliest, best, latest and the hits
    static std::string line(std::size_t ctx, std::size_t i, const sand::tracker::spill_slice& slice) {
      auto const& t = slice.interval;
      std::string result =
          fmt::format("{},{},{:.17g},{:.17g},{:.17g},hits", ctx, i, t.earliest(), t.best(), t.latest());
      for (auto const& key : slice.hits) {
        result += fmt::format(";{}", key.get());
      }
      return result;
    }

    /// (context, slice) -> line of the write run
    const std::map<std::pair<std::size_t, std::size_t>, std::string>& reference() const;

    double m_margin{0.};
    long long m_slices{-1};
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
      UFW_ASSERT(!r.empty(), "The csv {} must contain at least one slice.", file.string());
      return r;
    }();
    return ref;
  }

  void tracker_spill_slicer_check::check_slice(const std::string& where, const sand::tracker::tracker_hits& hits,
                                               const sand::tracker::spill_slice& slice) const {
    UFW_ASSERT(!slice.hits.empty(), "{} has no hit.", where);
    double const start = hits.at(slice.hits.front().get()).crossing_interval().earliest();
    double end         = hits.at(slice.hits.front().get()).crossing_interval().latest();
    for (std::size_t j = 1; j < slice.hits.size(); ++j) {
      auto const position = slice.hits[j].get();
      auto const previous = slice.hits[j - 1].get();
      auto const t        = hits.at(position).crossing_interval();
      auto const before   = hits.at(previous).crossing_interval().earliest();
      UFW_ASSERT(before < t.earliest() || (before == t.earliest() && previous < position),
                 "{}: the hits {} and {} are not in order.", where, previous, position);
      UFW_ASSERT(t.earliest() - end <= m_margin, "{} has a gap larger than the margin.", where);
      end = std::max(end, t.latest());
    }
    auto const& t = slice.interval;
    UFW_ASSERT(t.earliest() == start && t.latest() == end && t.best() == 0.5 * (start + end),
               "{} is {}, the hits give [{:.17g}, {:.17g}].", where, t, start, end);
  }

  void tracker_spill_slicer_check::run() {
    auto const ctx     = ufw::context::current()->id();
    auto const& hits   = get<sand::tracker::tracker_hits>("hits");
    auto const& slices = get<sand::tracker::spill_slices>("slices");

    std::vector<int> seen(hits.size(), 0);
    std::vector<std::string> lines;
    for (std::size_t i = 0; i < slices.size(); ++i) {
      auto const where = fmt::format("Context {}: slice {}", ctx, i);
      check_slice(where, hits, slices[i]);
      UFW_ASSERT(i == 0 || slices[i].interval.earliest() - slices[i - 1].interval.latest() > m_margin,
                 "{} starts within the margin of the previous one.", where);
      for (auto const& key : slices[i].hits) {
        ++seen.at(key.get());
      }
      lines.push_back(line(ctx, i, slices[i]));
    }
    for (std::size_t h = 0; h < seen.size(); ++h) {
      UFW_ASSERT(seen[h] == 1, "Context {}: hit {} is in {} slices.", ctx, h, seen[h]);
    }
    if (m_slices >= 0 && !hits.empty()) {
      UFW_ASSERT(slices.size() == static_cast<std::size_t>(m_slices), "Context {}: {} slices, {} expected.", ctx,
                 slices.size(), m_slices);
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
        UFW_ASSERT(it != ref.end() && it->second == lines[i], "Context {}: slice {} differs from the write run: {}",
                   ctx, i, lines[i]);
      }
      UFW_ASSERT(ref.count(std::make_pair(ctx, lines.size())) == 0, "Context {}: the write run had more slices.", ctx);
    }
    UFW_INFO("Context {}: {} hits in {} slices checked.", ctx, hits.size(), slices.size());
    for (auto const& l : lines) {
      UFW_INFO("  slice {}", l);
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_spill_slicer_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_spill_slicer_check)
