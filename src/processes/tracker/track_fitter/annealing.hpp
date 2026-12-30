#pragma once

#include "filter_and_smooth.hpp"
#include "fit_plane.hpp"

#include <particle_table/particle.hpp>
#include <tracker/state.h>
#include <tracker_kalman/tracker_kalman.hpp>

#include <vector>

namespace sand::tracker {

  /// Settings of anneal(): keys of sand::tracker::track_fitter.
  struct annealing_settings {
    std::vector<double> temperatures; ///< One fit for each, from the highest
    double chi2_cut;                  ///< A hit with a larger chi2 does not belong to the track
    int max_iterations;               ///< Most fits after those of the temperatures
    double convergence_threshold;     ///< The weights are final when none changes by more
  };

  /**
   * @brief Decide on which side of each wire a track passes, and which hits belong to it.
   *
   * The track is fitted several times. Each time the weight of a side is larger the closer the hit is to the track of
   * the fit before; at a high temperature the weights are similar, and every hit pulls the track a little.
   *
   * @param planes            Their weights are replaced: at the end, they are those of the returned track
   * @param start             On the first plane, with its covariance
   * @param radiation_lengths Crossed by the whole track
   * @return The last fit, or the first one that failed
   */
  smoothed_track anneal(std::vector<fit_plane>& planes, const state& start, const particle& particle,
                        double radiation_lengths, const annealing_settings& settings, const tracker_kalman& kalman);

} // namespace sand::tracker
