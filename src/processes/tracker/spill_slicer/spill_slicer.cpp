#include <time_windows/time_windows.hpp>
#include <spill_slicer.hpp>

#include <common/utils/settings_reader.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace sand::tracker {

  /**
   * \class sand::tracker::spill_slicer
   *
   * \brief Creates time windows from the crossing intervals of the tracker hits of the spill.
   *
   * The first step of the tracker pattern recognition: seed and track finding work on groups of hits compatible in
   * time. The module produces only the windows, as sand::reco::timeranges; the store of hits is not copied, split or
   * changed. Consumers read the store and the windows and slice locally with sand::reco::timeslicer, through
   * sand::tracker::hits_per_window() (time_windows/time_windows.hpp).
   *
   * Each hit carries the interval of the times at which its particle can have crossed the wire plane, given its TDC
   * (sand::tracker::wire_hit::crossing_interval()). The algorithm (sand::tracker::make_time_windows()):
   * 1. the hits are ordered by the start (earliest) of their interval, equal starts by position in the store;
   * 2. a hit joins the current window if its interval overlaps it or starts at most `margin` after its end, otherwise
   *    it opens the next window;
   * 3. a window is [earliest, latest): earliest the start of its first hit, latest the smallest double above the
   *    largest end of its hits (half-open, as the windows of sand::ecal::spill_slicer, so that the last hit is
   *    included); best is the median of the best times (interval midpoints) of its hits.
   *
   * The windows are ordered and disjoint by construction, and each hit belongs, by the start of its interval, to
   * exactly one of them. A window with fewer than `min_hits` hits is dropped, and its hits are in no window. An empty
   * store gives no window. The crossing interval of each hit is finite: the hit builder checks it.
   *
   * The choice of the margin is in docs/tracker/pattern_recognition.md, with the study of the windows on the spill
   * samples.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are
   * those of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name       | Type     | Unit | Range | Description                                                              |
   * |------------|----------|------|-------|--------------------------------------------------------------------------|
   * | `margin`   | `double` | ns   | >= 0  | Largest gap from the end of a window to the start of a hit that joins it |
   * | `min_hits` | `int`    | hits | >= 1  | Smallest number of hits of a window that is kept                         |
   *
   * Every number must be finite.
   *
   * Reference values:
   *
   * | Name       | Reference | Justification                                |
   * |------------|-----------|----------------------------------------------|
   * | `margin`   | 10.0      | Measured, issue 188: 3 x the largest gap (1) |
   * | `min_hits` | 1         | Hand-chosen: no window is dropped (2)        |
   *
   * (1) Measured, issue 188: the largest gap between the hits of a reconstructable particle is at most 3.1 ns over the
   * 56,572 reconstructable particles of the guns, single interactions and spills; 10 ns covers it three times over,
   * about 3 sigma of the 3.5 ns TDC resolution, and merges 2 of the 343 pairs of consecutive windows of different
   * interactions of the spills (docs/tracker/pattern_recognition.md, sections "Time windows" and "Choice of the
   * margin").
   *
   * (2) Hand-chosen: no window is dropped; the seed building has its own cut on the wires of a seed (min_wires of
   * sand::tracker::seeding::seed_builder).
   *
   * \subsection Dependencies
   * None.
   *
   * \subsection Requirements
   * | Name   | Type                          | Comment                                                                   |
   * |--------|-------------------------------|---------------------------------------------------------------------------|
   * | `hits` | `sand::tracker::tracker_hits` | The store `tracker_hits_store`, from sand::tracker::tracker_hit_builder    |
   *
   * \subsection Products
   * | Name         | Type                     | Comment                                                         |
   * |--------------|--------------------------|-----------------------------------------------------------------|
   * | `timeranges` | `sand::reco::timeranges` | The time windows of the tracker hits, ordered and disjoint      |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::spill_slicer" : { "margin" : 10.0, "min_hits" : 1 },
   *   "reqs" : { "hits" : "tracker_hits_store" },
   *   "prods" : { "timeranges" : "tracker_timeranges" }
   * }
   * \endcode
   */
  spill_slicer::spill_slicer()
    : process({{"hits", "sand::tracker::tracker_hits"}}, {{"timeranges", "sand::reco::timeranges"}}) {}

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::spill_slicer";

  } // namespace

  void spill_slicer::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read
    // (common/utils/settings_reader.h), the ranges once all the keys are read, so that a key left out of the reading
    // fails them with its value not set (NaN, s_unset_count)
    m_margin   = su::number(cfg, s_name, "margin");
    m_min_hits = su::integer<std::size_t>(cfg, s_name, "min_hits");
    su::check(s_name, su::first({su::number("margin", m_margin, 0., true),
                                 su::integer("min_hits", m_min_hits, std::size_t{1},
                                             std::numeric_limits<std::size_t>::max())}));
  }

  /// \brief Fills the windows of the hits of the current context.
  void spill_slicer::run() {
    const auto& hits = get<tracker_hits>("hits");
    auto& output     = set<reco::timeranges>("timeranges");
    output.clear();
    const auto windows = make_time_windows(hits, m_margin, m_min_hits);
    output.assign(windows.begin(), windows.end());
    UFW_DEBUG("{}: {} hits, {} time windows (margin {} ns, min_hits {}).", s_name, hits.size(), output.size(), m_margin,
              m_min_hits);
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::spill_slicer)
