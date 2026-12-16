#include "seed_finder.hpp"

#include <common/timerange.h>
#include <kalman/engine.hpp>
#include <seeding/seed_builder.hpp>
#include <tracker/hit.h>
#include <tracker/seed.h>
#include <tracker/time_windows.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <cstddef>
#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed_finder
   *
   * \brief Builds track seeds from the station points of each time window of the tracker: an initial state with a
   *        wide covariance, its momentum from a circle in the bending plane and its time from the TDC of its wires.
   *
   * The second step of the tracker pattern recognition, after the time windows of sand::tracker::spill_slicer and
   * before the track finding. In each window (the hits of sand::tracker::hits_per_window()):
   *
   * 1. **Station points.** In each view of each station, hits on adjacent wires (sand::geoinfo::tracker_info::wire::
   *    is_adjacent(), restricted to one view) form a group. The groups of three views cross in a point if they agree
   *    within `points.max_chi2`; two groups of different views make a point flagged as two-view when neither is in a
   *    point of three views (seeding::make_station_points()). The views of a station are its distinct wire
   *    directions; the coordinate across the wires is measured by every view, the one along them only through the
   *    stereo angle, and the covariance of each point says so.
   * 2. **Triplets.** From the most downstream station, each unused point with points of two stations upstream, at most
   *    `triplets.max_gap` stations skipped (default 1, the design choice; values above 1 have not been studied): a
   *    straight line in the non-bending coordinate (cut `max_line_chi2`), a circle in the bending plane, the plane
   *    orthogonal to the field of sand::geoinfo at the last point, for the slopes and q/p (seeding::circle_state()).
   *    The motion is assumed downstream (+z).
   * 3. **Time.** The state and the time are fitted to the TDC of the wires of the triplet, one hit per wire (the
   *    earliest), with the measurement model of the Kalman fit (sand::tracker::kalman::wire_time(), calibration of the
   *    engine) and the time of flight at beta = 1 (seeding::fit_seed()). For each wire the model gives the crossing
   *    time at the seed plane that explains its TDC; the time of the seed is their least-squares mean with the fitted
   *    state. The sides of the wires passed are not known: the fit starts from the triplet state and from copies of
   *    it moved by `fit.start_offsets` [mm] along the bending coordinate (the one that all the views measure), and
   *    keeps the smallest chi2. The chi2 of this fit steers the search only.
   * 4. **Quality.** The seed holds the fitted state and the hits of the fit; its chi2 and ndf are those of
   *    sand::tracker::kalman::seed_quality() on them, as for every seeder (see sand::tracker::seed). A seed whose fit
   *    fails, whose time is outside its window by more than `window_tolerance`, whose momentum is below
   *    `min_momentum` or whose chi2 / ndf of seed_quality() is above `max_chi2_ndf` is rejected, as is one whose
   *    seed_quality() fails (its status is not ok: a propagation to a wire that fails, a residual that is not finite;
   *    counted, and logged with UFW_DEBUG); a triplet with fewer than `min_wires` wires is not fitted. Of the
   *    triplets ending on one point, the one with the smallest chi2 / ndf is kept; the seeds of a station are accepted
   *    by increasing chi2 / ndf, each with points not yet in a seed if `unique_points`.
   * 5. **Covariance.** Diagonal: `covariance.sigma_x`, `sigma_y`, `sigma_tx` and `sigma_ty` for x, y, tx and ty
   *    (x and tx are less precise: the wires measure mainly y, x only through the stereo views); for q/p the
   *    variance of the fit of step 3, scaled by chi2 / ndf when above 1, plus (`covariance.sigma_qop_relative` q/p)^2
   *    for the multiple scattering, which the fit does not model, at least `covariance.sigma_qop_min`^2; for t the
   *    variance of the fit, scaled as q/p, plus the square of the largest time difference of the other starts within
   *    `fit.ambiguity_chi2` of the best chi2.
   *
   * The steps of one window are those of the global sand::tracker::seeding::seed_builder (seeding::build_seeds(),
   * seed_pipeline.hpp), which the reseeding of the track finder (sand::tracker::tracker_track_finder) calls too: one
   * configuration of the seeds for the job, in "globals". The module only slices the hits by window, calls the
   * builder on all the hits of each window and collects the seeds.
   *
   * The seeds are ordered by window, then in the order they are accepted: by station from downstream, then by chi2 /
   * ndf, then by point. The order and the values depend on the hits only. See docs/tracker/pattern_recognition.md,
   * section "Seeds", for the studies behind the settings.
   *
   * \subsection Configuration
   * None: the settings of the seeds are those of the global sand::tracker::seeding::seed_builder, in "globals"; the
   * reference configuration config/tracker/seed_finder.json has no key. configure() asks for the builder, so that an
   * error of its configuration stops the job at configuration.
   *
   * A job with this module must list "sand::tracker::seeding::seed_builder" in "globals", with every key of its
   * reference configuration config/tracker/seed_builder.json. Without it, configure() fails and ufw prints
   * `Caught exception during configuration of task sand::tracker::seed_finder: [json.exception.out_of_range.403] key
   * 'sand::tracker::seeding::seed_builder' not found` (docs/tracker/configuration.md, section "The global of the
   * seeds").
   *
   * \subsection Dependencies
   * | Type                                   | Comment                                                       |
   * |----------------------------------------|---------------------------------------------------------------|
   * | `sand::tracker::seeding::seed_builder` | The seed building: settings, stations of sand::geoinfo        |
   * | `sand::tracker::kalman::engine`        | Session for the fit and seed_quality(): calibration, settings |
   *
   * \subsection Requirements
   * | Name         | Type                          | Comment                                                   |
   * |--------------|-------------------------------|-----------------------------------------------------------|
   * | `hits`       | `sand::tracker::tracker_hits` | `tracker_hits_store`, from sand::tracker::tracker_hit_builder |
   * | `timeranges` | `sand::reco::timeranges`      | The time windows, from sand::tracker::spill_slicer        |
   *
   * \subsection Products
   * | Name    | Type                   | Comment                                       |
   * |---------|------------------------|-----------------------------------------------|
   * | `seeds` | `sand::tracker::seeds` | The seeds of all the windows, see above       |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::seed_finder" : {},
   *   "reqs" : { "hits" : "tracker_hits_store", "timeranges" : "tracker_timeranges" },
   *   "prods" : { "seeds" : "tracker_seeds" }
   * }
   * \endcode
   */
  seed_finder::seed_finder()
    : process({{"hits", "sand::tracker::tracker_hits"}, {"timeranges", "sand::reco::timeranges"}},
              {{"seeds", "sand::tracker::seeds"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::seed_finder";

  } // namespace

  void seed_finder::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // The global is built at its first instance<>(): here, so that its configuration is checked before any event
    instance<seeding::seed_builder>();
  }

  /// \brief Fills the seeds of the time windows of the current context.
  void seed_finder::run() {
    auto const& hits    = get<tracker_hits>("hits");
    auto const& windows = get<reco::timeranges>("timeranges");
    auto& output        = set<seeds>("seeds");
    output.clear();
    auto const& builder = instance<seeding::seed_builder>();
    if (!m_session) {
      m_session = instance<sand::tracker::kalman::engine>().make_session();
    }
    auto const keys          = hits_per_window(hits, windows);
    std::size_t const before = m_counters.quality_failed;
    for (std::size_t iw = 0; iw < windows.size(); ++iw) {
      auto r = builder.build(hits, keys[iw], iw, windows[iw], m_session);
      m_counters.quality_failed += r.counters.quality_failed;
      for (auto& sd : r.seeds) {
        output.push_back(std::move(sd));
      }
    }
    UFW_DEBUG("{}: {} windows, {} seeds; {} fitted triplets dropped because seed_quality() failed ({} in the job).",
              s_name, windows.size(), output.size(), m_counters.quality_failed - before, m_counters.quality_failed);
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::seed_finder)
