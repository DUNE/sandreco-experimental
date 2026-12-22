#include <kalman/tracker_hit.hpp>

#include <cmath>

namespace sand::tracker::kalman {

  sand::reco::timerange crossing_time(double tdc, double max_radius, double wire_length, const reco_calibration& cal) {
    double const latest   = tdc - cal.t0_offset;
    double const earliest = tdc - (cal.drift_time(max_radius) + wire_length / cal.wire_velocity + cal.t0_offset);
    return sand::reco::timerange(0.5 * (earliest + latest), earliest, latest);
  }

  sand::tracker::wire_hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                                   const sand::geoinfo::tracker_info::wire& w, const reco_calibration& cal) {
    return sand::tracker::wire_hit(digit_index, d.channel(), d.tdc(),
                                   crossing_time(d.tdc(), w.max_radius, w.length(), cal));
  }

} // namespace sand::tracker::kalman
