#include <tracker/digi.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * \class sand::test::drift_digi_reference_check
   *
   * \brief Compares tracker digis read back by the ROOT streamer with the in-memory reference.
   *
   * Reads the text file written by \ref sand::test::drift_digi_reference_write in
   * 402_drift_digi_streamer_write.json and, for every context, checks that the digis read from the
   * ROOT file have the same channel, data source, TDC, ADC and signals (channel, arrival time,
   * energy and true hit index), in the same order. Doubles are compared bit by bit. The reference
   * must hold at least one digi with signals, so that the test cannot pass on empty input.
   *
   * 407_drift_digi_reproducible.json and 408_fast_digi_generic_drift_reproducible.json use it on a second
   * digitization of the same events with the same seed, made in another job (the reference comes from 402
   * and 401): sand::drift::drift_fast_digi and sand::drift::drift_fast_generic_digi must give the same
   * digis, bit by bit and in the same order.
   *
   * \subsection Configuration
   * | Parameter Name | Type     | Unit | Required/Default | Description                                  |
   * |----------------|----------|------|------------------|----------------------------------------------|
   * | `reference`    | `string` |      | Required         | Reference text file, relative to ufw-basepath. |
   *
   * \subsection Requirements
   * | Name   | Type                     | Comment                        |
   * |--------|--------------------------|--------------------------------|
   * | `digi` | `sand::tracker::digits`  | Digits read by the ROOT streamer |
   */
  struct drift_digi_reference_check : public ufw::process {
    drift_digi_reference_check();
    ~drift_digi_reference_check() override;
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// One signal of the reference file.
    struct reference_signal {
      uint64_t channel  = 0;
      uint64_t t_bits   = 0;
      uint64_t e_bits   = 0;
      std::size_t hit   = 0;
    };

    /// One digi of the reference file.
    struct reference_digi {
      uint64_t channel  = 0;
      int source        = 0;
      uint64_t tdc_bits = 0;
      uint64_t adc_bits = 0;
      std::vector<reference_signal> signals;
    };

    std::map<uint64_t, std::vector<reference_digi>> m_reference;
    std::size_t m_checked_contexts = 0;
    std::size_t m_checked_digis    = 0;
  };

  /// \brief Declares the single requirement \c digi.
  drift_digi_reference_check::drift_digi_reference_check() : process({{"digi", "sand::tracker::digits"}}, {}) {}

  /// \brief Reports how many digis and contexts were compared.
  drift_digi_reference_check::~drift_digi_reference_check() {
    UFW_INFO("Compared {} digis in {} contexts", m_checked_digis, m_checked_contexts);
  }

  /// \brief Loads the reference file and checks that it is not trivially empty.
  void drift_digi_reference_check::configure(const ufw::config& cfg) {
    process::configure(cfg);
    const auto path = cfg.path_at("reference");
    std::ifstream in(path);
    UFW_ASSERT(in.is_open(), "Cannot open reference file '{}'", path.string());
    std::string line;
    std::size_t with_signals = 0;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      uint64_t ctx = 0;
      reference_digi ref;
      std::size_t nsignals = 0;
      is >> ctx >> ref.channel >> ref.source >> ref.tdc_bits >> ref.adc_bits >> nsignals;
      UFW_ASSERT(!is.fail(), "Malformed reference line '{}'", line);
      ref.signals.resize(nsignals);
      for (auto& s : ref.signals) {
        is >> s.channel >> s.t_bits >> s.e_bits >> s.hit;
      }
      UFW_ASSERT(!is.fail(), "Malformed reference line '{}'", line);
      with_signals += nsignals > 0 ? 1 : 0;
      m_reference[ctx].push_back(std::move(ref));
    }
    UFW_ASSERT(with_signals > 0, "Reference file '{}' holds no digi with signals", path.string());
    UFW_INFO("Loaded reference for {} contexts, {} digis with signals", m_reference.size(), with_signals);
  }

  /// \brief Compares the digis of the current context with the reference.
  void drift_digi_reference_check::run() {
    const auto& digis = get<sand::tracker::digits>("digi");
    const auto ctx    = static_cast<uint64_t>(ufw::context::current()->id());
    const auto it     = m_reference.find(ctx);
    UFW_ASSERT(it != m_reference.end() || digis.empty(), "Context {} has {} digis but no reference", ctx,
               digis.size());
    static const std::vector<reference_digi> none;
    const auto& reference = it != m_reference.end() ? it->second : none;
    UFW_ASSERT(digis.size() == reference.size(), "Context {}: {} digis read, {} in the reference", ctx, digis.size(),
               reference.size());

    // Count the mismatches of every field over the whole context, so that the log shows which members
    // are lost, then fail once.
    std::size_t bad_channel = 0;
    std::size_t bad_source  = 0;
    std::size_t bad_tdc     = 0;
    std::size_t bad_adc     = 0;
    std::size_t bad_nsigs   = 0;
    std::size_t bad_sig_channel = 0;
    std::size_t bad_sig_time    = 0;
    std::size_t bad_sig_energy  = 0;
    std::size_t bad_sig_hit     = 0;
    for (std::size_t i = 0; i < reference.size(); ++i) {
      const auto& d   = digis[i];
      const auto& ref = reference[i];
      const double tdc = d.tdc();
      const double adc = d.adc();
      uint64_t tdc_bits = 0;
      uint64_t adc_bits = 0;
      std::memcpy(&tdc_bits, &tdc, sizeof(tdc));
      std::memcpy(&adc_bits, &adc, sizeof(adc));
      bad_channel += d.channel().raw != ref.channel ? 1 : 0;
      bad_source += static_cast<int>(d.data_source()) != ref.source ? 1 : 0;
      bad_tdc += tdc_bits != ref.tdc_bits ? 1 : 0;
      bad_adc += adc_bits != ref.adc_bits ? 1 : 0;
      bad_nsigs += d.true_hits().size() != ref.signals.size() ? 1 : 0;
      std::size_t j = 0;
      for (const auto& signal : d.true_hits()) {
        if (j >= ref.signals.size())
          break;
        const auto& rs = ref.signals[j++];
        const double t = signal.arrival_time;
        const double e = signal.energy;
        uint64_t t_bits = 0;
        uint64_t e_bits = 0;
        std::memcpy(&t_bits, &t, sizeof(t));
        std::memcpy(&e_bits, &e, sizeof(e));
        bad_sig_channel += signal.channel.raw != rs.channel ? 1 : 0;
        bad_sig_time += t_bits != rs.t_bits ? 1 : 0;
        bad_sig_energy += e_bits != rs.e_bits ? 1 : 0;
        bad_sig_hit += signal.get() != rs.hit ? 1 : 0;
      }
    }
    UFW_INFO("Context {}: {} digis, mismatches: channel {}, source {}, tdc {}, adc {}, nsignals {}, "
             "signal channel {}, time {}, energy {}, hit {}",
             ctx, reference.size(), bad_channel, bad_source, bad_tdc, bad_adc, bad_nsigs, bad_sig_channel,
             bad_sig_time, bad_sig_energy, bad_sig_hit);
    UFW_ASSERT(bad_channel + bad_source + bad_tdc + bad_adc + bad_nsigs + bad_sig_channel + bad_sig_time +
                   bad_sig_energy + bad_sig_hit == 0,
               "Context {}: digis read back differ from the reference", ctx);
    ++m_checked_contexts;
    m_checked_digis += reference.size();
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::drift_digi_reference_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::drift_digi_reference_check)
