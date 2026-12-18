#pragma once
#include <vector>
#include <utility>
#include <common/sand.h>
#include <common/digi.h>

namespace sand::reco {

  class waveform : public digi<sand::truth_index> {
   public:
    using digi_base_type = digi<sand::truth_index>;

    template <typename Func, typename... Args>
    void for_each(Func&& f, Args&&... args) const {
      for (size_t i = 0u; i != m_samples.size(); ++i) {
        std::forward<Func>(f)(m_samples[i], std::forward<Args...>(args)...);
      }
    }

    waveform() : digi_base_type(), m_sample_period(NAN) {}

    waveform(channel_id c, time t_start, source src, size_t n_samples, double sample_period)
      : digi_base_type(c, t_start, src), m_samples(n_samples), m_sample_period(sample_period) {}

    double& at(size_t idx) { return m_samples.at(idx); }
    double at(size_t idx) const { return m_samples.at(idx); }

    size_t size() const { return m_samples.size(); }

    auto begin() { return m_samples.begin(); }
    auto end() { return m_samples.end(); }
    auto begin() const { return m_samples.begin(); }
    auto end() const { return m_samples.end(); }
    template <typename... Args>
      auto erase(Args&&... args) { return m_samples.erase(std::forward<Args>(args)...); }
    template <typename... Args>
      auto insert(Args&&... args) { return m_samples.insert(std::forward<Args>(args)...); }
    
    double sample_period() const {
      return m_sample_period;
    }

   private:
    std::vector<double> m_samples;
    double m_sample_period;
  };
} // namespace sand::reco

SAND_DATA_COLLECTION(sand::reco, waveform, waveforms)
UFW_DECLARE_UNMANAGED_DATA(sand::reco::digi<sand::truth_index>)
