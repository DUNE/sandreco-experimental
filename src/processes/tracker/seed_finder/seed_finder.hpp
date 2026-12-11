#pragma once

#include "seeding.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>
#include <kalman/propagator.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <ufw/process.hpp>

#include <cstddef>
#include <unordered_map>
#include <vector>

namespace sand::tracker {

  /// Track seeds from station points in each time window of the tracker, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    /// Settings of the seed finder, from the configuration (see the .cpp for their meaning and defaults)
    struct settings {
      seeding::point_config points{9.0, 0.05};                               ///< Station points
      seeding::triplet_config triplets{2.0, 9.0, 1};                         ///< Triplets
      seeding::fit_config fit{10, 0.01, 20.0, 0.5, 0.01, {0., -4., 4.}, 4.}; ///< Fit of the TDC of the wires
      std::size_t min_wires{7};                                              ///< Least number of wires of a seed
      double max_chi2_ndf{10.};       ///< Largest chi2 / ndf of the fit of the wires
      double min_momentum{20.};       ///< Least momentum of a seed [MeV]
      double window_tolerance{10.};   ///< Largest distance of the seed time outside its window [ns]
      bool unique_points{true};       ///< A station point is in at most one seed
      double sigma_position{5.};      ///< Standard deviation of x and y in the covariance [mm]
      double sigma_slope{0.1};        ///< Standard deviation of tx and ty in the covariance
      double sigma_qop_relative{0.5}; ///< Multiple scattering term of the standard deviation of q/p, relative to |q/p|
      double sigma_qop_min{1e-4};     ///< Least standard deviation of q/p [1/MeV]
    };

    seed_finder();
    void configure(const ufw::config& cfg) override;
    void run() override;

    /// The settings, as configured
    const settings& configuration() const { return m_settings; }

   private:
    /// Where a wire is: its station in z order, its view, its identifier
    struct wire_place {
      std::size_t station; ///< Position of its station in the stations ordered by z
      std::size_t view;    ///< View of the wire in its station
      std::size_t id;      ///< Identifier of the wire, in the order of the geometry
    };

    /// Order the stations by z and the views of each station by the direction of their wires, once per job.
    void prepare_geometry(const sand::geoinfo::tracker_info& tracker);

    settings m_settings;                         ///< The configuration
    bool m_prepared{false};                      ///< Whether the geometry is prepared
    std::vector<std::size_t> m_station_of_order; ///< Index in stations() by z order
    std::unordered_map<const sand::geoinfo::tracker_info::wire*, wire_place> m_places; ///< Place of each wire
    sand::field_probe m_probe;                                                         ///< Field of the propagations
    sand::tracker::kalman::propagator_config m_propagator{}; ///< Runge-Kutta settings of the engine
    sand::tracker::kalman::reco_calibration m_calibration{}; ///< Calibration of the engine
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
