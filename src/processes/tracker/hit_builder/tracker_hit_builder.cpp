#include <tracker_hit_builder.hpp>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/engine.hpp>
#include <kalman/tracker_hit.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_hit_builder
   *
   * \brief Builds the store of tracker hits, `tracker_hits`, from the digits of the tracker.
   *
   * One sand::tracker::wire_hit per digit, in the order of the digits, so that the position of a hit in the store is
   * the position of its digit in the collection (sand::tracker::wire_hit::digit()). Each hit is made by
   * sand::tracker::kalman::make_hit() with the wire of the digit, sand::geoinfo::tracker_info::wire_at() of its
   * channel, and the reconstruction calibration of the Kalman engine (drift and wire velocities, t0 offset), for the
   * interval of the crossing times compatible with the TDC. The hits are shared between the tracks, which hold keys
   * into the store (sand::tracker::track).
   *
   * \subsection Configuration
   * None.
   *
   * \subsection Dependencies
   * | Type                             | Comment                                                         |
   * |----------------------------------|-----------------------------------------------------------------|
   * | `sand::geoinfo`                  | Wires of the tracker                                            |
   * | `sand::tracker::kalman::engine`  | Reconstruction calibration; the job configures it in "globals" |
   *
   * The engine needs a field in sand::geoinfo (key "field_model") and its full configuration, see
   * sand::tracker::kalman::engine; with the "none" material model it needs no sand::material_table.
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
   *   "sand::tracker::tracker_hit_builder" : {},
   *   "reqs" : { "digi" : "drift_digi" },
   *   "prods" : { "hits" : "tracker_hits_store" }
   * }
   * \endcode
   */
  tracker_hit_builder::tracker_hit_builder()
    : process({{"digi", "sand::tracker::digits"}}, {{"hits", "sand::tracker::tracker_hits"}}) {}

  /// \brief Fills the store with one hit per digit of the current context.
  void tracker_hit_builder::run() {
    const auto& digits = get<sand::tracker::digits>("digi");
    auto& hits         = set<sand::tracker::tracker_hits>("hits");
    UFW_ASSERT(&hits == &sand::tracker::tracker_hits_store(),
               "The product 'hits' of sand::tracker::tracker_hit_builder must have the public id tracker_hits_store, "
               "the id of the store of tracker hits.");
    UFW_ASSERT(hits.empty(), "The store of tracker hits must be empty at the start of a context, it has {} hits.",
               hits.size());
    const auto& tracker = instance<sand::geoinfo>().tracker();
    const auto& cal     = instance<sand::tracker::kalman::engine>().calibration();
    for (std::size_t i = 0; i < digits.size(); ++i) {
      const auto& d = digits[i];
      hits.push_back(sand::tracker::kalman::make_hit(i, d, tracker.wire_at(d.channel()), cal));
    }
    UFW_DEBUG("sand::tracker::tracker_hit_builder: {} hits from {} digits.", hits.size(), digits.size());
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::tracker_hit_builder)
