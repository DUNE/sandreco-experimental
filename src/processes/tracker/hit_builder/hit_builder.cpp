#include <hit_builder.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/tracker_calibration.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/utils.hpp>

#include <cmath>
#include <stdexcept>

namespace sand::tracker {

  /**
   * \class sand::tracker::hit_builder
   *
   * \brief Builds the store of tracker hits, `tracker_hits`, from the digits of the tracker.
   *
   * One sand::tracker::wire_hit per digit, in the order of the digits, so that the position of a hit in the store is
   * the position of its digit in the collection (sand::tracker::wire_hit::digit()). Each hit is made by make_hit(), a
   * private member function of the module, with the wire of the digit, sand::geoinfo::tracker_info::wire_at() of its
   * channel, and the calibration of that wire (sand::tracker::tracker_calibration), for the
   * interval of the crossing times compatible with the TDC. The hits are shared between the tracks, which hold keys
   * into the store (sand::tracker::track). make_hit() is the only check of the crossing interval: every hit of the
   * store has a finite one, and a digit whose interval is not finite stops the job (ufw::exception).
   *
   * Two configuration errors of the job are seen at the first event, as std::invalid_argument: a product `hits` with
   * another public id than `tracker_hits_store`, and a store that is not empty at the start of a context (another
   * module produces it).
   *
   * \subsection Configuration
   * None.
   *
   * \subsection Dependencies
   * | Type                                 | Comment                                                   |
   * |--------------------------------------|-----------------------------------------------------------|
   * | `sand::geoinfo`                      | Wires of the tracker                                      |
   * | `sand::tracker::tracker_calibration` | Calibration of the wires, configured in "globals"         |
   *
   * \subsection Requirements
   * | Name   | Type                    | Comment                     |
   * |--------|-------------------------|-----------------------------|
   * | `digi` | `sand::tracker::digits` | Digits of the tracker       |
   *
   * \subsection Products
   * | Name   | Type                          | Comment                                                            |
   * |--------|-------------------------------|--------------------------------------------------------------------|
   * | `hits` | `sand::tracker::tracker_hits` | One hit per digit, in digit order. Its public id must be `tracker_hits_store`, the id of the store (SAND_SHARED_COLLECTION), so that keys resolve against it |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::hit_builder" : {},
   *   "reqs" : { "digi" : "drift_digi" },
   *   "prods" : { "hits" : "tracker_hits_store" }
   * }
   * \endcode
   */
  hit_builder::hit_builder()
    : process({{"digi", "sand::tracker::digits"}}, {{"hits", "sand::tracker::tracker_hits"}}) {}

  wire_hit hit_builder::make_hit(std::size_t digit_index, const digi& digit, const geoinfo::tracker_info::wire& wire,
                                 const wire_calibration& calibration) {
    // The time model of kalman::expected_tdc() solved for the time of the track: the two must change together
    double const max_drift_time  = wire.max_radius / calibration.drift_velocity;
    double const max_signal_time = wire.length() / calibration.wire_velocity;
    double const latest          = digit.tdc() - calibration.t0;
    double const earliest        = digit.tdc() - (max_drift_time + max_signal_time + calibration.t0);
    reco::timerange const interval(0.5 * (earliest + latest), earliest, latest);
    // The only check of the crossing interval of a hit: the time windows and the time order of the hits rely on it
    if (!std::isfinite(interval.earliest()) || !std::isfinite(interval.best()) || !std::isfinite(interval.latest())) {
      UFW_ERROR("sand::tracker::make_hit: digit {} (TDC {} ns) has a crossing interval {} that is not finite.",
                digit_index, digit.tdc(), interval);
    }
    return wire_hit(digit_index, digit.channel(), digit.tdc(), interval);
  }

  /// \brief Fills the store with one hit per digit of the current context.
  void hit_builder::run() {
    const auto& digits = get<sand::tracker::digits>("digi");
    auto& hits         = set<sand::tracker::tracker_hits>("hits");
    // Configuration errors of the job, which configure() cannot see: the public id of a product is resolved here, and
    // a store that is not empty has another producer
    if (&hits != &sand::tracker::tracker_hits_store()) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::hit_builder: the product 'hits' must have the public id "
                                        "tracker_hits_store, the id of the store of tracker hits.");
    }
    if (!hits.empty()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::hit_builder: the store of tracker hits has {} hits at the start of a "
                             "context: another module of the job produces it.",
                             hits.size()));
    }
    const auto& tracker     = instance<sand::geoinfo>().tracker();
    const auto& calibration = instance<sand::tracker::tracker_calibration>();
    for (std::size_t i = 0; i < digits.size(); ++i) {
      const auto& wire = tracker.wire_at(digits[i].channel());
      hits.push_back(make_hit(i, digits[i], wire, calibration.at(wire)));
    }
    UFW_DEBUG("sand::tracker::hit_builder: {} hits from {} digits.", hits.size(), digits.size());
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::hit_builder)
