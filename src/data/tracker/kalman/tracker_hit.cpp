#include <kalman/tracker_hit.hpp>

#include <cmath>
#include <stdexcept>

namespace sand::tracker::kalman {

  sand::reco::timerange crossing_time(double tdc, double max_radius, double wire_length, const reco_calibration& cal) {
    double const latest   = tdc - cal.t0_offset;
    double const earliest = tdc - (cal.drift_time(max_radius) + wire_length / cal.wire_velocity + cal.t0_offset);
    return sand::reco::timerange(0.5 * (earliest + latest), earliest, latest);
  }

  sand::tracker::hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                              const sand::geoinfo::tracker_info::wire& w, const reco_calibration& cal) {
    double const length = w.length();
    if (!(length > 0.)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::make_hit: the wire of digit {} has zero length", digit_index));
    }
    sand::pos_3d const centre = w.head + 0.5 * w.direction();
    sand::dir_3d const axis   = w.direction() / length;
    return sand::tracker::hit(digit_index, d.channel(), centre, axis, crossing_time(d.tdc(), w.max_radius, length, cal),
                              w.max_radius, d.tdc());
  }

} // namespace sand::tracker::kalman
