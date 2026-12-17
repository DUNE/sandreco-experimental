#pragma once

#include <common/hit.h>
#include <common/sand.h>

#include <cstddef>
#include <limits>

namespace sand::tracker {

  /**
   * \class sand::tracker::hit
   *
   * \brief A tracker hit: one digit on one wire, with what can be said about it before any track is known.
   *
   * One hit per digit of sand::tracker::digits, in the store `tracker_hits` (public id `tracker_hits_store`), shared
   * between the tracks that use it: a track holds keys into the store (sand::tracker::tracker_hits_index), never
   * copies. The hit holds only track-independent content; what depends on a track (left-right side, drift radius,
   * weight, residual) is in the track (sand::tracker::track::hit_on_track).
   *
   * Base quantities (sand::reco::hit):
   * - centre(): midpoint of the wire [mm];
   * - axis(): unit vector along the wire, from the readout end (head) to the far end (tail);
   * - t(): interval of the times at which the particle can have crossed the wire plane, given the TDC [ns]. With the
   *   reconstruction calibration of the Kalman engine (drift velocity v_d, wire velocity v_w, offset t0) and the model
   *   TDC = t + d / v_d + L / v_w + t0 (docs/kalman/measurement_update.md), d in [0, max_radius] and L in [0, wire
   *   length]: earliest = TDC - (max_radius / v_d + length / v_w + t0), latest = TDC - t0, best = midpoint;
   * - width(): maximum drift radius of the cell [mm], also given by max_radius().
   *
   * The maximum radius, like the centre and the axis, is a copy of the geometry for the users of the hit that do
   * not have sand::geoinfo; the reconstruction reads the wire from the geometry (sand::geoinfo::tracker_info::wire_at()
   * of channel()).
   *
   * Specific quantities: the position of the digit in its collection, the channel of the wire and the TDC. The TDC
   * is kept, although the digit has it, so that a track can be refitted from the hit store and the geometry alone.
   *
   * Hits are made by sand::tracker::kalman::make_hit() (kalman/tracker_hit.hpp, engine layer), which reads the wire
   * from sand::geoinfo and the calibration from the engine; the module sand::tracker::tracker_hit_builder fills the
   * store with it.
   */
  class hit : public reco::hit {
   public:
    /// Value of digit() for a hit that does not come from a digit (default constructed)
    static constexpr std::size_t no_digit = std::numeric_limits<std::size_t>::max();

    /// Default constructor required by ROOT; all quantities invalid
    hit() = default;

    /**
     * @brief Hit from its quantities.
     * @param digit      Position of the digit in its sand::tracker::digits collection
     * @param channel    Readout channel of the wire
     * @param centre     Midpoint of the wire [mm]
     * @param axis       Unit vector along the wire, from head to tail
     * @param t          Crossing-time interval [ns]
     * @param width      Width of the base hit: the maximum drift radius of the cell [mm]
     * @param tdc        TDC of the digit [ns]
     */
    hit(std::size_t digit, channel_id channel, const pos_3d& centre, const dir_3d& axis, const time& t, double width,
        double tdc)
      : reco::hit(centre, axis, t, width), m_digit(digit), m_channel(channel), m_tdc(tdc) {}

    /// Position of the digit in the sand::tracker::digits collection the hits were built from
    std::size_t digit() const { return m_digit; }

    /// Readout channel of the wire: the wire is sand::geoinfo::tracker_info::wire_at(channel())
    channel_id channel() const { return m_channel; }

    /// Maximum drift radius of the cell [mm]: the same value as width(), where it is stored
    double max_radius() const { return width(); }

    /// TDC of the digit [ns]
    double tdc() const { return m_tdc; }

   private:
    std::size_t m_digit{no_digit};                                 ///< Position of the digit in its collection
    channel_id m_channel{};                                        ///< Readout channel of the wire
    double m_tdc{std::numeric_limits<double>::quiet_NaN()};        ///< TDC of the digit [ns]
  };

} // namespace sand::tracker

SAND_SHARED_COLLECTION(sand::tracker, hit, tracker_hits)
