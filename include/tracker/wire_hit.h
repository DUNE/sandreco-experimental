#pragma once

#include <common/data.h>
#include <common/sand.h>
#include <common/timerange.h>

#include <cstddef>
#include <limits>

namespace sand::tracker {

  /**
   * \class sand::tracker::wire_hit
   *
   * \brief A tracker hit: one digit on one wire, with what can be said about it before any track is known.
   *
   * The hit says that a wire gave a signal, and that the particle can have crossed the plane of the wire in an
   * interval of times. It does not know where along the wire the particle passed, at which distance from the wire, or
   * on which side: these depend on a track, and are in the track (sand::tracker::track::hit_on_track: side, drift
   * radius, weight, residual). The hit is a measurement on a wire, not a sand::reco::hit, whose centre, axis and time
   * describe a reconstructed particle.
   *
   * Content:
   * - digit(): the position of the digit in its sand::tracker::digits collection;
   * - channel(): the readout channel of the wire. The wire itself is sand::geoinfo::tracker_info::wire_at(channel());
   * - tdc(): the TDC of the digit [ns];
   * - crossing_interval(): the interval of the times at which the particle can have crossed the plane of the wire,
   *   given the TDC, the wire and the reconstruction calibration [ns]. The formula is that of
   *   sand::tracker::kalman::crossing_time() (kalman/measurement.hpp). Every hit of the store has a finite interval:
   *   the hit builder checks it as it makes the hit.
   *
   * The channel and the TDC are kept, although the digit has them, so that a track can be refitted from the store of
   * hits and the geometry alone.
   *
   * One hit per digit of sand::tracker::digits, in the store `tracker_hits` (public id `tracker_hits_store`), shared
   * between the tracks that use it: a track holds keys into the store (sand::tracker::tracker_hits_index), never
   * copies. Hits are made by the module sand::tracker::tracker_hit_builder with sand::tracker::make_hit() (its
   * make_hit.hpp), which reads the wire from sand::geoinfo and the calibration from the Kalman engine.
   */
  class wire_hit {
   public:
    /// Default constructor required by ROOT: an invalid hit, with NaN TDC and interval and no digit
    wire_hit() = default;

    /**
     * @brief Hit from its quantities.
     * @param digit             Position of the digit in its sand::tracker::digits collection
     * @param channel           Readout channel of the wire
     * @param tdc               TDC of the digit [ns]
     * @param crossing_interval Times at which the particle can have crossed the plane of the wire [ns]
     */
    wire_hit(std::size_t digit, channel_id channel, double tdc, const reco::timerange& crossing_interval)
      : m_digit(digit), m_channel(channel), m_tdc(tdc), m_crossing_interval(crossing_interval) {}

    /// Position of the digit in the sand::tracker::digits collection the hits were built from; the largest
    /// std::size_t for a default constructed hit
    std::size_t digit() const { return m_digit; }

    /// Readout channel of the wire: the wire is sand::geoinfo::tracker_info::wire_at(channel())
    channel_id channel() const { return m_channel; }

    /// TDC of the digit [ns]
    double tdc() const { return m_tdc; }

    /// Times at which the particle can have crossed the plane of the wire [ns], see
    /// sand::tracker::kalman::crossing_time()
    const reco::timerange& crossing_interval() const { return m_crossing_interval; }

   private:
    /// Value of m_digit for a hit that does not come from a digit (default constructed)
    static constexpr std::size_t no_digit = std::numeric_limits<std::size_t>::max();

    std::size_t m_digit{no_digit};                          ///< Position of the digit in its collection
    channel_id m_channel{};                                 ///< Readout channel of the wire
    double m_tdc{std::numeric_limits<double>::quiet_NaN()}; ///< TDC of the digit [ns]
    reco::timerange m_crossing_interval;                    ///< Crossing-time interval [ns]; NaN by default
  };

} // namespace sand::tracker

SAND_SHARED_COLLECTION(sand::tracker, wire_hit, tracker_hits)
