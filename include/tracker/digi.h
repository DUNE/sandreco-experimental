#pragma once

#include <common/digi.h>
#include <common/sand.h>

namespace sand::tracker {

  /// @brief A raw signal: one hit recorded on a tracker channel, wrapping its truth.
  struct signal : sand::truth_index {
    /// @brief Default constructor required by ROOT; channel, energy and arrival time are invalid.
    signal() : sand::truth_index(), channel(), energy(NAN), arrival_time(NAN) {}

    /// @param ch Readout channel receiving this signal.
    /// @param idx Originating deposited-energy hit.
    /// @param e Deposited energy of the hit.
    /// @param t Raw arrival time at the readout [ns].
    signal(channel_id ch, truth_index idx, double e, double t)
      : truth_index(idx), channel(ch), energy(e), arrival_time(t) {}

    channel_id channel;
    double energy;
    double arrival_time;
  };

  /// @brief Digitized tracker signal with timing, charge and the truth of the contributing signals.
  ///
  /// Extends reco::digi with an ADC measurement; the inherited time is the TDC value and the
  /// inherited truth is the combined set of the signals contributing to the digi.
  struct digi : reco::digi<signal> {
    using digi_base_type = reco::digi<signal>;
    /// @brief Default constructor produces an invalid digi, required by ROOT, do not use
    digi() : digi_base_type() {}
    /// @brief Constructor for a simulation digi
    digi(channel_id ch, time t, double a) : digi_base_type(ch, t, source::sim), m_adc(a) {}

    /// @brief Analog-to-digital conversion value representing charge
    double adc() const { return m_adc; }

    /// @brief The TDC time coincides with the best estimate for the digi time
    double tdc() const { return t(); }

   private:
    double m_adc = NAN;
  };
} // namespace sand::tracker

// Each of these gets a ROOT streamer only when declared: without the signal declaration its
// TClass is not loadable and the set inside sand::truth is lost; without the base declarations
// the digi's channel, time and source are lost when writing to ROOT files. See tests 402/403.
UFW_DECLARE_UNMANAGED_DATA(sand::tracker::signal)
UFW_DECLARE_UNMANAGED_DATA(sand::truth<sand::tracker::signal>)
UFW_DECLARE_UNMANAGED_DATA(sand::reco::digi<sand::tracker::signal>)
SAND_DATA_COLLECTION(sand::tracker, digi, digits)
