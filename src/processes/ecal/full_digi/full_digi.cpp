#include <full_digi.hpp>
#include <geoinfo/ecal_info.hpp>
#include <ecal/digit.h>
#include <ecal/photo_electron.h>

#include <ufw/factory.hpp>

namespace sand::ecal {
  void full_digi::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Time window for integrating photo-electrons into a single pulse
    m_int_time_window = cfg.at("int_time_window");
    // Dead time window during which no new pulses can be detected
    m_dead_time_window = cfg.at("dead_time_window");
    // Minimum signal required to trigger a digitized signal
    m_discri_threshold = cfg.at("discri_threshold");
    //ADC conversion factor (to get amplitude in mV)
    m_adc_conversion = cfg.at("adc_conversion");
    // Length of the PMT signal
    m_pmt_signal_length = cfg.at("pmt_signal_length");
    //Number of samples of the PMT waveform
    m_samples = cfg.at("samples");
    // Standard deviation of the gaussian response of the PMT (~ transit time spread)
    m_pmt_sigma = cfg.at("pmt_sigma");
    // Decay time of the PMT signal
    m_pmt_tau = cfg.at("pmt_tau");
    // Time offset for the integration of the PMT signal
    m_time_offset = cfg.at("time_offset");
    // Scale factor for signal normalization
    m_scale_factor = cfg.at("scale_factor");
    // Saturation level of the PMT signal (3.2 V)
    m_saturation_level = cfg.at("saturation_level");
    //Parameters of the saturation plateau : p0 + p1 * exp(p2 * Npe)
    m_p1Sat = cfg.at("p1Sat");
    m_p2Sat = cfg.at("p2Sat");
  }

  full_digi::full_digi() : process({{"pes", "sand::ecal::pes_container"}}, {{"digi", "sand::ecal::digits_container"}, {"waveforms", "sand::reco::waveforms"}}) {
    UFW_DEBUG("Creating a ecal full digitization process at {}", fmt::ptr(this));
  }

  void full_digi::run() {
    UFW_DEBUG("Running a ecal full digitization process at {}", fmt::ptr(this));
    // Get ECAL geometry information
    const auto& gecal = instance<geoinfo>().ecal();
    // Get input photo-electron collection
    auto& pes = get<sand::ecal::pes_container>("pes");
    // Get output digitized signal collection
    auto& digi = set<sand::ecal::digits_container>("digi");
    auto& waveforms = set<sand::reco::waveforms>("waveforms");

    // Process photo-electrons for each PMT channel
    for (auto [pmt, pe_collection] : pes.collection) {
      // UFW_DEBUG("Pmt sid: {}", pmt.channel >> 24);
      //UFW_DEBUG("Pmt mod: {}", pmt.channel >> 16 & 0xFF);
      //UFW_DEBUG("Pmt row: {}", pmt.channel >> 8 & 0xFF);
      //UFW_DEBUG("Pmt col: {}", pmt.channel & 0xFF);
      //UFW_DEBUG("Pmt det: {}", pmt.link);
      UFW_DEBUG("Pmt : {}, {}, {}, {}, {}", pmt.link, (pmt.channel >> 16) & 0xFF, (pmt.channel >> 8) & 0xFF, pmt.channel & 0xFF, pmt.channel >> 24);
      // Sort photo-electrons by arrival time for temporal processing
      std::sort(pe_collection.begin(), pe_collection.end(),
                [](const auto& a, const auto& b) { return a.arrival_time < b.arrival_time; });

      // TODO: implement full digitization
            // Initialize sliding window starting with first photo-electron
      auto start_pe         = pe_collection.begin();
      auto start_int_window = start_pe->arrival_time;
      auto this_pe          = start_pe;
      
      // Sliding window loop: collect PEs within integration window
      while (true) {
        // Find all photo-electrons within the integration time window
        while (this_pe->arrival_time < start_int_window + m_int_time_window && this_pe != pe_collection.end()) {
	  UFW_DEBUG("Pe time: {}", this_pe->arrival_time);
          this_pe++;
        }
	// Count photo-electrons in current window
        auto pe_count = std::distance(start_pe, this_pe); // No +1, that's wrong 
        UFW_DEBUG("Number of pe : {}", pe_count);      
	
	// Simulate PMT waveform, to get adc, tdc, and ToT

	double t_start = start_int_window - m_time_offset;     
	reco::waveform waveform(pmt, t_start, t_start + m_pmt_signal_length, reco::waveform::source::sim, m_samples);
	  
	double timeStep = m_pmt_signal_length/m_samples;
	double actTime = t_start;
	for (double& sample : waveform) {
	  actTime += timeStep;
	  double pmtSignal = 0.0;
	  auto ipe = start_pe;
	  while (ipe != this_pe) {
	    pmtSignal += single_pe_response(actTime, ipe->arrival_time, start_int_window);
	    ipe++;
	  }
	  if(pmtSignal > 1.e-3) sample = pmtSignal;
	}
	
   // Waveforms are normalized assuming 1 pe ~ 1 mV (at least for low signals) [scale_factor = 1.5]
       
	std::transform(waveform.begin(), waveform.end(), waveform.begin(), [this](double x) {return x * m_scale_factor;});
	double maxwf = *std::max_element(waveform.begin(), waveform.end());
	UFW_DEBUG("Max: {}", maxwf);
	// Check threshold
	if(maxwf > m_discri_threshold){ 
	  double areawf = std::accumulate(waveform.begin(), waveform.end(), 0.) * timeStep;
	  UFW_DEBUG("Area: {}", areawf);
	    
	    // Check PMT saturation (at ~ 3.2 V)
	    
	  if(maxwf > m_saturation_level) {
	    UFW_DEBUG("#################################");
	    UFW_DEBUG("#################################");
	    UFW_DEBUG("--------->Saturated-------->: {}, {}", maxwf, pe_count);
	    UFW_DEBUG("#################################");
	    UFW_DEBUG("#################################");
	    auto nAboveSat = std::count_if(waveform.begin(), waveform.end(), [this](double value) {
	      return value > m_saturation_level;});
	    
	    //Calculate the width of the saturation plateau
	    int nflat = m_p1Sat * std::exp(m_p2Sat * maxwf) / timeStep;
	    
	    auto is = std::find_if(waveform.begin(), waveform.end(), [this](double value) {
	      return value > m_saturation_level;});
	    int startSat = std::distance(waveform.begin(), is);
	    waveform.erase(waveform.begin() + startSat, waveform.begin() + startSat + nAboveSat);
	    waveform.insert(waveform.begin() + startSat, nflat, m_saturation_level);
	    //Update area calculation
	    areawf = std::accumulate(waveform.begin(), waveform.end(), 0.) * timeStep;
	  }
	  
	  // Calculate tdc and ToT with fixed threshold discriminator
	  
	  auto istep = std::find_if(waveform.begin(), waveform.end(), [this](double value) {
	    return value > m_discri_threshold;});
	  //UFW_DEBUG("Above thr: {}", *istep);
	  int tBin = std::distance(waveform.begin(), istep);
	  //UFW_DEBUG("Bin above thr: {}", tBin);
	  double tdc = tBin * timeStep + t_start;
	  //UFW_DEBUG("Tdc: {}", tdc);
	  double adc = areawf * m_adc_conversion;
	  //UFW_DEBUG("Adc: {}", adc);
	  
	  auto deltaT = std::count_if(waveform.begin(), waveform.end(), [this](double value) {
	    return value > m_discri_threshold;});
	  double tot = deltaT * timeStep;
	  //UFW_DEBUG("ToT: {}", tot);
	  
	  // Create digitized signal with PMT channel, timing window, and measurements
	  digits_container::digit signal(pmt, tdc, adc, tot);
	  // ADC simulated with a conversion factor 
	  //	 static_cast<double>(pe_count), tot);
	  
	  // Collect all truth hits from photo-electrons in this pulse
	  auto it = start_pe;
	  
	  // Add truth hit information from all contributing photo-electrons
	  while (it != this_pe) {
	    signal.insert(*it);
	    it++;
	  }
	  // Include the boundary photo-electron if it exists
	  if (this_pe != pe_collection.end())
	    signal.insert(*this_pe);
	  
	  // Store the digitized signal in output collection
	  digi.digits.push_back(signal);
	  // Store the waveform in output collection
	  
	  
	  //	    UFW_INFO("waveform sum: {}", std::accumulate(waveform.begin(), waveform.end(), 0.));
	  waveforms.emplace_back(std::move(waveform));
	  
	  
	  // Skip photo-electrons in the dead time window after signal detection
	  while (this_pe->arrival_time < start_int_window + m_int_time_window + m_dead_time_window
		 && this_pe != pe_collection.end()) {
	    this_pe++;
	  }
	  // Check if we've processed all photo-electrons
	  if (this_pe == pe_collection.end())
	    break;
	  // Restart search from after dead time
	  start_pe = std::next(this_pe);
	  
	} else {
	  // Pulse below threshold: advance starting point and continue searching
	  if (start_pe == pe_collection.end())
	    break;
	  //	  start_pe = std::next(start_pe);
	  start_pe = std::next(start_pe);
	}
	// Update integration window with next starting photo-electron
	start_int_window = start_pe->arrival_time;
	this_pe          = start_pe;
      }
    }
  }
  
  double full_digi::single_pe_response(double act_time, double pe_time, double t0){
    double signal = exp(-0.5 * pow((act_time - pe_time) / m_pmt_sigma, 2)) * exp(-(act_time - pe_time)/m_pmt_tau);
    
    return signal;
  }

} // namespace sand::ecal
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::ecal::full_digi)
