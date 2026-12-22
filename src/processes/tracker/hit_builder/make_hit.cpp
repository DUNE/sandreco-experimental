#include "make_hit.hpp"

#include <ufw/utils.hpp>

#include <cmath>

namespace sand::tracker {

  sand::tracker::wire_hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                                   const sand::geoinfo::tracker_info::wire& w, const kalman::reco_calibration& cal) {
    auto const t = kalman::crossing_time(d.tdc(), w.max_radius, w.length(), cal);
    // The only check of the crossing interval of a hit: the time windows and the time order of the hits rely on it
    if (!std::isfinite(t.earliest()) || !std::isfinite(t.best()) || !std::isfinite(t.latest())) {
      UFW_ERROR("sand::tracker::make_hit: digit {} (TDC {} ns) has a crossing interval {} that is not finite.",
                digit_index, d.tdc(), t);
    }
    return sand::tracker::wire_hit(digit_index, d.channel(), d.tdc(), t);
  }

} // namespace sand::tracker
