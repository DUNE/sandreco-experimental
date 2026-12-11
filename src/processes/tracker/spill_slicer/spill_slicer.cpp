#include <make_time_windows.hpp>
#include <spill_slicer.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <initializer_list>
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
   * sand::tracker::hits_per_window() (tracker/time_windows.h).
   *
   * Each hit carries the interval of the times at which its particle can have crossed the wire plane, given its TDC
   * (sand::tracker::hit::t()). The algorithm (sand::tracker::make_time_windows()):
   * 1. the hits are ordered by the start (earliest) of their interval, equal starts by position in the store;
   * 2. a hit joins the current window if its interval overlaps it or starts at most `margin` after its end, otherwise
   *    it opens the next window;
   * 3. a window is [earliest, latest): earliest the start of its first hit, latest the smallest double above the
   *    largest end of its hits (half-open, as the windows of sand::ecal::spill_slicer, so that the last hit is
   *    included); best is the median of the best times (interval midpoints) of its hits.
   *
   * The windows are ordered and disjoint by construction, and each hit belongs, by the start of its interval, to
   * exactly one of them. A window with fewer than `min_hits` hits is dropped, and its hits are in no window. An empty
   * store gives no window. A hit whose interval is not finite raises an error.
   *
   * The choice of the margin is in docs/tracker/pattern_recognition.md, with the study of the windows on the spill
   * samples.
   *
   * \subsection Configuration
   * | Name       | Type    | Unit | Required/Default | Description                                                               |
   * |------------|---------|------|------------------|---------------------------------------------------------------------------|
   * | `margin`   | double  | ns   | Required         | Largest gap between the end of a window and the start of a hit that joins it; >= 0. Recommended: 10 |
   * | `min_hits` | integer |      | Default: 1       | Smallest number of hits of a window that is kept; >= 1                    |
   *
   * Unknown keys are rejected.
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
   *   "sand::tracker::spill_slicer" : { "margin" : 10.0 },
   *   "reqs" : { "hits" : "tracker_hits_store" },
   *   "prods" : { "timeranges" : "tracker_timeranges" }
   * }
   * \endcode
   */
  spill_slicer::spill_slicer()
    : process({{"hits", "sand::tracker::tracker_hits"}}, {{"timeranges", "sand::reco::timeranges"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::spill_slicer";

    /// Throw if cfg is not an object or has a key that is not in allowed.
    void check_keys(const ufw::json& cfg, std::initializer_list<std::string_view> allowed) {
      if (!cfg.is_object()) {
        UFW_ERROR("{}: the configuration must be an object, got {}.", s_name, cfg.dump());
      }
      for (auto const& item : cfg.items()) {
        if (std::find(allowed.begin(), allowed.end(), item.key()) == allowed.end()) {
          UFW_ERROR("{}: unknown key '{}' in the configuration.", s_name, item.key());
        }
      }
    }

  } // namespace

  void spill_slicer::configure(const ufw::config& cfg) {
    process::configure(cfg);
    check_keys(cfg, {"margin", "min_hits"});

    if (!cfg.contains("margin")) {
      UFW_ERROR("{}: missing required key 'margin'.", s_name);
    }
    auto const& margin = cfg.at("margin");
    if (!margin.is_number()) {
      UFW_ERROR("{}: 'margin' must be a finite number >= 0 [ns], got {}.", s_name, margin.dump());
    }
    double const value = margin;
    if (!(value >= 0.) || !std::isfinite(value)) {
      // the value, not the json text: a NaN or infinite number is written as null
      UFW_ERROR("{}: 'margin' must be a finite number >= 0 [ns], got {}.", s_name, value);
    }
    m_margin = value;

    m_min_hits = 1;
    if (cfg.contains("min_hits")) {
      auto const& mh = cfg.at("min_hits");
      if (!mh.is_number_integer()) {
        UFW_ERROR("{}: 'min_hits' must be an integer of at least 1, got {}.", s_name, mh.dump());
      }
      long long const n = mh;
      if (n < 1) {
        UFW_ERROR("{}: 'min_hits' must be an integer of at least 1, got {}.", s_name, mh.dump());
      }
      m_min_hits = static_cast<std::size_t>(n);
    }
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
