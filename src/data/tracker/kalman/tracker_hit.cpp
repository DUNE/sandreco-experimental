#include <kalman/tracker_hit.hpp>

namespace sand::tracker::kalman {

  sand::tracker::hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                              const sand::geoinfo::tracker_info::wire& w, const reco_calibration& cal) {
    double const length = w.length();
    sand::pos_3d const centre = w.head + 0.5 * w.direction();
    sand::dir_3d const axis   = w.direction() / length;
    return sand::tracker::hit(digit_index, d.channel(), centre, axis, crossing_time(d.tdc(), w.max_radius, length, cal),
                              w.max_radius, d.tdc());
  }

} // namespace sand::tracker::kalman
