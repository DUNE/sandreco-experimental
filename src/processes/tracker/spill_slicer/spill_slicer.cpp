#include "spill_slicer.hpp"

#include "make_spill_slices.hpp"

#include <common/utils/settings_reader.h>
#include <tracker/spill_slice.h>
#include <tracker/wire_hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::spill_slicer
   *
   * \brief Divides the hits of the spill into slices, the groups of hits compatible in time.
   *
   * The first step of the tracker pattern recognition: seed and track finding work slice by slice. Every hit is in
   * exactly one slice (sand::tracker::spill_slice), as a key in the store of hits, which does not change.
   *
   * Each hit has the interval of the times at which its particle can have crossed the wire plane
   * (sand::tracker::wire_hit::crossing_interval()). In the order of the start of these intervals, a hit joins the
   * current slice if it starts at most `margin` after its end; otherwise it opens the next slice
   * (make_spill_slices.hpp).
   *
   * The choice of the margin is in docs/tracker/pattern_recognition.md, with the study of the slices on the spill
   * samples.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing or unknown key, a value of the wrong type or
   * out of its range throws std::invalid_argument with a message that names the module and the key. The reference
   * values are those of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name     | Type     | Unit | Range | Description                                                             |
   * |----------|----------|------|-------|-------------------------------------------------------------------------|
   * | `margin` | `double` | ns   | >= 0  | Largest gap from the end of a slice to the start of a hit that joins it |
   *
   * The margin must be finite.
   *
   * Reference values:
   *
   * | Name     | Reference | Justification                                |
   * |----------|-----------|----------------------------------------------|
   * | `margin` | 10.0      | Measured, issue 188: 3 x the largest gap (1) |
   *
   * (1) Measured, issue 188: the largest gap between the hits of a reconstructable particle is at most 3.1 ns over the
   * 56,572 reconstructable particles of the guns, single interactions and spills; 10 ns covers it three times over,
   * about 3 sigma of the 3.5 ns TDC resolution, and merges 2 of the 343 pairs of consecutive slices of different
   * interactions of the spills (docs/tracker/pattern_recognition.md, sections "Spill slices" and "Choice of the
   * margin").
   *
   * \subsection Dependencies
   * None.
   *
   * \subsection Requirements
   * | Name   | Type                          | Comment                                                         |
   * |--------|-------------------------------|-----------------------------------------------------------------|
   * | `hits` | `sand::tracker::tracker_hits` | The store `tracker_hits_store`, from sand::tracker::hit_builder |
   *
   * \subsection Products
   * | Name     | Type                          | Comment                                                      |
   * |----------|-------------------------------|--------------------------------------------------------------|
   * | `slices` | `sand::tracker::spill_slices` | The slices of the hits: ordered by time, disjoint, not empty |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::spill_slicer" : { "margin" : 10.0 },
   *   "reqs" : { "hits" : "tracker_hits_store" },
   *   "prods" : { "slices" : "tracker_slices" }
   * }
   * \endcode
   */
  spill_slicer::spill_slicer()
    : process({{"hits", "sand::tracker::tracker_hits"}}, {{"slices", "sand::tracker::spill_slices"}}) {}

  namespace {

    namespace su = sand::utils;

    constexpr std::string_view s_name = "sand::tracker::spill_slicer";

  } // namespace

  void spill_slicer::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read
    // (common/utils/settings_reader.h). A key that is not known stops the job: an old one must not be ignored
    su::known_keys(cfg, s_name, {"margin"});
    m_margin = su::number(cfg, s_name, "margin");
    su::check(s_name, su::number("margin", m_margin, 0., true));
  }

  /// \brief Fills the slices of the hits of the current context.
  void spill_slicer::run() {
    const auto& hits = get<tracker_hits>("hits");
    auto& output     = set<spill_slices>("slices");
    output.clear();
    for (auto& slice : make_spill_slices(hits, m_margin)) {
      output.push_back(std::move(slice));
    }
    UFW_DEBUG("{}: {} hits, {} slices (margin {} ns).", s_name, hits.size(), output.size(), m_margin);
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::spill_slicer)
