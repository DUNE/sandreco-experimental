#include "make_hit.hpp"

#include <ufw/utils.hpp>

#include <cmath>

namespace sand::tracker {

  sand::tracker::hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                              const sand::geoinfo::tracker_info::wire& w, const kalman::reco_calibration& cal) {
    double const length = w.length();
    sand::pos_3d const centre = w.head + 0.5 * w.direction();
    sand::dir_3d const axis   = w.direction() / length;
    auto const t              = kalman::crossing_time(d.tdc(), w.max_radius, length, cal);
    // The only check of the crossing interval of a hit: the time windows and the time order of the hits rely on it
    if (!std::isfinite(t.earliest()) || !std::isfinite(t.best()) || !std::isfinite(t.latest())) {
      UFW_ERROR("sand::tracker::make_hit: digit {} (TDC {} ns) has a crossing interval {} that is not finite.",
                digit_index, d.tdc(), t);
    }
    return sand::tracker::hit(digit_index, d.channel(), centre, axis, t, w.max_radius, d.tdc());
  }

} // namespace sand::tracker
