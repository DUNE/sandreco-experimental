#pragma once

#include <kalman_engine/kalman_bridge/kalman_wire.hpp>
#include <particle_table/particle.hpp>
#include <tracker/state.h>
#include <tracker_kalman/tracker_kalman.hpp>

#include <optional>
#include <vector>

namespace sand::tracker {

  /// Settings of fit_time(): keys of sand::tracker::seed_finder.
  struct time_fit_settings {
    double prior_qop;      ///< Error on q/p = 0 [1/MeV]
    double ambiguity_chi2; ///< Solutions closer than this in chi2 are ambiguous
    double min_momentum;   ///< Least momentum of a solution [MeV]
  };

  /// The times that a particle of a slice can have.
  struct time_limits {
    double earliest; ///< [ns]
    double latest;   ///< [ns]

    bool contain(double time) const { return time >= earliest && time <= latest; }
  };

  /// A state that agrees with the signals of the wires.
  struct time_fit {
    tracker::state state; ///< On the plane of the starting state, with its covariance
    double chi2;          ///< Of the wires, with the distance of the state from each of them
    int ndf;              ///< Wires minus 6
  };

  /**
   * @brief Find the time of a track, with the other five parameters, from the signals of a few wires.
   *
   * The time of a signal depends on the side on which the particle passed. Every combination of sides is a linear
   * least-squares problem for the correction to the starting state; the combination with the smallest chi2 is solved a
   * second time from its solution. The combinations almost as good as the best one, with a time within the limits,
   * widen the covariance. See docs/tracker/pattern_recognition.md, section "Seeds".
   *
   * @param start    Starting state; its time and its covariance are not used
   * @param hits     The hits, one per wire
   * @param particle The particle of the propagation
   * @param limits   Only for the solutions that widen the covariance: the time of the result is not checked
   * @return Nothing with fewer than 7 hits, if a propagation fails, or if the momentum is below min_momentum
   */
  std::optional<time_fit> fit_time(const state& start, const std::vector<const kalman::located_hit*>& hits,
                                   const particle& particle, const tracker_kalman& kalman, const time_limits& limits,
                                   const time_fit_settings& settings);

} // namespace sand::tracker
