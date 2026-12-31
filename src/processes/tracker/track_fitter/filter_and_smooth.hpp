#pragma once

#include "fit_plane.hpp"

#include <particle_table/particle.hpp>
#include <tracker/state.h>
#include <tracker_kalman/tracker_kalman.hpp>

#include <string>
#include <vector>

namespace sand::tracker {

  /// The track that agrees best with the hits of some planes.
  struct smoothed_track {
    std::vector<state> states; ///< One for each plane, in the order of the planes; empty if the fit failed
    double chi2;
    std::string failure; ///< What failed, and where; empty if the fit succeeded
  };

  /**
   * @brief Fit a track to its hits, with the weights as they are: one filter through the planes, in their order, and
   *        one smoother back.
   *
   * The equations are linear only near a given track. This is the reference, if there is one; otherwise it is the
   * prediction of the filter on each plane.
   *
   * @param planes            Along the fit or against it, but in order of z; at least one
   * @param start             On the first plane, with its covariance
   * @param radiation_lengths Crossed by the whole track
   * @param variance_scale    Multiplies the variance of every TDC
   * @param reference         A successful fit on the same planes, or null
   */
  smoothed_track filter_and_smooth(const std::vector<fit_plane>& planes, const state& start, const particle& particle,
                                   double radiation_lengths, double variance_scale, const smoothed_track* reference,
                                   const tracker_kalman& kalman);

} // namespace sand::tracker
