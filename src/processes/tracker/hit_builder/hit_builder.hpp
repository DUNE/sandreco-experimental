#pragma once

#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/wire_calibration.hpp>

#include <tracker/digi.h>
#include <tracker/wire_hit.h>

#include <ufw/process.hpp>

#include <cstddef>

namespace sand::tracker {

  /// Builds the store of tracker hits from the digits: one hit per digit, in digit order. See the .cpp.
  class hit_builder : public ufw::process {
   public:
    hit_builder();
    void run() override;

   private:
    /**
     * @brief The tracker hit of a digit.
     *
     * The crossing interval holds every time at which the particle can have crossed the plane of the wire: from the
     * longest drift (the maximum radius) at the far end of the wire to no drift at the readout end. The time resolution
     * is not included.
     *
     * @param digit_index Position of the digit in its sand::tracker::digits collection
     * @param d           The digit
     * @param w           The wire of the digit: sand::geoinfo::tracker_info::wire_at(d.channel()). Precondition: it
     *                    has a length, as every wire of sand::geoinfo
     * @param calibration The calibration of the wire
     * @return The hit, whose crossing interval is finite (earliest, best and latest): the time windows
     *         (make_time_windows()) and the time order of the hits (time_ordered_hits()) rely on it and do not check it
     * @throws ufw::exception if the crossing interval is not finite (a digit with a TDC that is not finite)
     */
    static sand::tracker::wire_hit make_hit(std::size_t digit_index, const sand::tracker::digi& d,
                                            const sand::geoinfo::tracker_info::wire& w,
                                            const wire_calibration& calibration);
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::hit_builder)
