#pragma once

#include "seeding.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/measurement.hpp>
#include <kalman/session.hpp>
#include <magnetic_field/magnetic_field.hpp>

#include <ufw/process.hpp>

#include <cstddef>
#include <unordered_map>
#include <vector>

namespace sand::tracker {

  /// Track seeds from station points in each time window of the tracker, with momentum and time. See the .cpp.
  class seed_finder : public ufw::process {
   public:
    /**
     * @brief Settings of the seed finder, from the configuration (see the .cpp for the keys).
     *
     * Every value here is the default of a configuration key; the comment of each says where it comes from (also in
     * docs/tracker/pattern_recognition.md, section "Seeds").
     */
    struct settings {
      /// points.max_chi2 = 9: the 99.73% quantile (3 sigma) of a chi2 with 1 degree of freedom (two coordinates from
      /// three views). points.min_crossing = 0.05: a geometric scale, below sin(5 deg) = 0.087, the smallest angle
      /// between two views of the drift geometry, so that every pair of views of a station crosses, and above 0, so
      /// that parallel views do not
      seeding::point_config points{9.0, 0.05};
      /// triplets.max_slope = 2 (63 deg from z in the bending plane): hand-chosen, to be tuned with the seed
      /// validation (issue 189: particles above it have no seed). triplets.max_line_chi2 = 9: the 99.73% quantile of a
      /// chi2 with 1 degree of freedom (a line through three points). triplets.max_gap = 1: the design choice of issue
      /// 189 (three stations, at most one skipped); values above 1 are accepted but have not been studied
      seeding::triplet_config triplets{2.0, 9.0, 1};
      /// bending_frame.min_sin = 0.1: hand-chosen; the field must be at least about 6 deg from z for the stations to
      /// measure its curvature (the field of SAND is along x, sine 1)
      double bending_min_sin{0.1};
      /// fit.max_iterations = 10: hand-chosen, to be tuned with the seed validation. fit.convergence = 0.01 ns: a
      /// resolution scale, 1/350 of the 3.5 ns TDC resolution. fit.prior_position = 20 mm: a geometric scale, the wire
      /// pitch (a station point is known within a cell). fit.prior_slope = 0.5 and fit.prior_qop = 0.01 /MeV
      /// (100 MeV): hand-chosen, wide compared with the errors of the triplet (slopes 0.03, issue 189), to be tuned.
      /// fit.start_offsets = [0, -4, 4] mm: measured, issue 189 (seven starts gain at most 1.4 points within 5 ns on
      /// the guns). fit.ambiguity_chi2 = 4: the chi2 difference of 2 sigma on one parameter (the time)
      seeding::fit_config fit{10, 0.01, 20.0, 0.5, 0.01, {0., -4., 4.}, 4.};
      /// min_wires = 7: 6 parameters + 1, the least number for ndf >= 1 (also the lower bound of the key)
      std::size_t min_wires{7};
      /// max_chi2_ndf = 5: the 99.73% quantile (3 sigma) of chi2 / ndf at the typical ndf = 3 (4.7), cut on chi2 / ndf
      /// of kalman::seed_quality(); measured, issue 189: against 10, t within 5 ns +2 to +4 points and half the fakes,
      /// for 0 to 2 points of efficiency
      double max_chi2_ndf{5.};
      /// min_momentum = 20 MeV: hand-chosen, to be tuned with the seed validation
      double min_momentum{20.};
      /// window_tolerance = 10 ns: the margin of the spill slicer (issue 188), about 3 sigma of the TDC resolution
      double window_tolerance{10.};
      /// unique_points = true: hand-chosen (one seed per downstream station point), to be tuned with the validation
      bool unique_points{true};
      /// covariance.sigma_position = 5 mm: measured, issue 189, above the widest core of the x residual (2.5 mm, e-
      /// 250 MeV, 3.6 mm with max_chi2_ndf 10)
      double sigma_position{5.};
      /// covariance.sigma_slope = 0.1: measured, issue 189, above the widest core of the tx residual (0.055; 0.077
      /// with max_chi2_ndf 10)
      double sigma_slope{0.1};
      /// covariance.sigma_qop_relative = 0.5: measured, issue 189 (q/p pulls of core sigma 0.5 to 0.9 above 250 MeV)
      double sigma_qop_relative{0.5};
      /// covariance.sigma_qop_min = 1e-4 /MeV: hand-chosen, the q/p of 10 GeV, a floor for straight seeds
      double sigma_qop_min{1e-4};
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
    std::unordered_map<const sand::geoinfo::tracker_info::wire*, wire_place> m_places; ///< Place of each wire
    sand::field_probe m_probe;                ///< Field lookup, for the bending frame of each triplet
    sand::tracker::kalman::session m_session; ///< Propagations and calibration of the engine
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_finder)
