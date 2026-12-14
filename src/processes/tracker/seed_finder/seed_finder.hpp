#pragma once

#include "seed_pipeline.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>
#include <kalman/session.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <ufw/process.hpp>

namespace sand::tracker {

  /// Track seeds from station points in each time window of the tracker, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    /// Settings of the seed finder: those of the seed building, shared with the reseeding of the track finder
    using settings = seeding::pipeline_settings;

    seed_finder();
    void configure(const ufw::config& cfg) override;
    void run() override;

    /// The settings, as configured
    const settings& configuration() const { return m_settings; }

    /// The counters of the job: the fitted triplets dropped because kalman::seed_quality() failed
    const seeding::build_counters& counters() const { return m_counters; }

   private:
    settings m_settings;                      ///< The configuration
    bool m_prepared{false};                   ///< Whether the geometry is prepared
    seeding::station_layout m_layout;         ///< Stations and views of the tracker, by z
    sand::field_probe m_probe;                ///< Field lookup, for the bending frame of each triplet
    sand::tracker::kalman::session m_session; ///< Propagations and calibration of the engine
    seeding::build_counters m_counters;       ///< Counters of the job
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
