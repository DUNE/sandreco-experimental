#include <tracker/digi.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cstdint>
#include <cstring>
#include <fstream>

namespace sand::test {

  /**
   * \class sand::test::drift_digi_reference_write
   *
   * \brief Writes the in-memory tracker digis to a plain text reference file.
   *
   * Used by 402_drift_digi_streamer_write.json together with sand::root::tree_streamer: the same
   * digits are written both to a ROOT file and, by this process, to a text file that does not go
   * through any ROOT dictionary. 403_drift_digi_streamer_read.json reads the digits back with the
   * ROOT streamer and compares them with this reference
   * (\ref sand::test::drift_digi_reference_check). 401_fast_digi_generic_drift.json writes one too,
   * and 407/408 compare a second digitization with the same seed with the references of 402/401.
   *
   * One line per digi: context id, then the digi channel, data source, bit pattern of the TDC, bit
   * pattern of the ADC, and the number of signals; then, for each signal in order, its channel, the
   * bit patterns of the arrival time and the energy, and the true hit index. Doubles are stored as
   * their bit pattern so that the comparison is exact.
   *
   * \subsection Configuration
   * | Parameter Name | Type     | Unit | Required/Default | Description                                  |
   * |----------------|----------|------|------------------|----------------------------------------------|
   * | `reference`    | `string` |      | Required         | Output text file, relative to ufw-basepath.  |
   *
   * \subsection Requirements
   * | Name   | Type                     | Comment                    |
   * |--------|--------------------------|----------------------------|
   * | `digi` | `sand::tracker::digits`  | Digits to use as reference |
   */
  struct drift_digi_reference_write : public ufw::process {
    drift_digi_reference_write();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    std::ofstream m_out;
  };

  /// \brief Declares the single requirement \c digi.
  drift_digi_reference_write::drift_digi_reference_write() : process({{"digi", "sand::tracker::digits"}}, {}) {}

  /// \brief Opens the reference file, truncating any previous content.
  void drift_digi_reference_write::configure(const ufw::config& cfg) {
    process::configure(cfg);
    const auto path = cfg.path_at("reference", ufw::config::io::overwrite | ufw::config::io::file);
    m_out.open(path, std::ios::trunc);
    UFW_ASSERT(m_out.is_open(), "Cannot open reference file '{}'", path.string());
  }

  /// \brief Appends one line per digi of the current context to the reference file.
  void drift_digi_reference_write::run() {
    const auto& digis = get<sand::tracker::digits>("digi");
    const auto ctx    = static_cast<uint64_t>(ufw::context::current()->id());
    std::size_t nsignals = 0;
    for (const auto& d : digis) {
      const double tdc = d.tdc();
      const double adc = d.adc();
      uint64_t tdc_bits = 0;
      uint64_t adc_bits = 0;
      std::memcpy(&tdc_bits, &tdc, sizeof(tdc));
      std::memcpy(&adc_bits, &adc, sizeof(adc));
      m_out << ctx << ' ' << d.channel().raw << ' ' << static_cast<int>(d.data_source()) << ' ' << tdc_bits << ' '
            << adc_bits << ' ' << d.true_hits().size();
      for (const auto& signal : d.true_hits()) {
        const double t = signal.arrival_time;
        const double e = signal.energy;
        uint64_t t_bits = 0;
        uint64_t e_bits = 0;
        std::memcpy(&t_bits, &t, sizeof(t));
        std::memcpy(&e_bits, &e, sizeof(e));
        m_out << ' ' << signal.channel.raw << ' ' << t_bits << ' ' << e_bits << ' ' << signal.get();
      }
      m_out << '\n';
      nsignals += d.true_hits().size();
    }
    m_out.flush();
    UFW_INFO("Writing {} reference digis ({} signals) for context {}", digis.size(), nsignals, ctx);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::drift_digi_reference_write)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::drift_digi_reference_write)
