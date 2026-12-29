#pragma once

#include <common/data.h>
#include <tracker/state.h>
#include <tracker/wire_hit.h>

#include <cstddef>
#include <limits>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed
   *
   * \brief The start of a track: a state, the hits it was made from, and its quality. The contract between any seeding
   *        algorithm and the Kalman fit.
   *
   * Each seeder writes its own collection (sand::tracker::seeds, with a public id of its configuration): the collection
   * says which seeder made a seed. What is specific to an algorithm (stations, station points, intermediate fits) stays
   * inside it. See docs/tracker/pattern_recognition.md, section "Seeds".
   *
   * \par State
   * For the seeds of sand::tracker::seed_finder the plane of the state is the most downstream wire plane of the hits;
   * any plane is allowed. The time on another plane follows with the time of flight at beta = 1
   * (sand::tracker::seeding::s_seed_time_particle). The covariance is the uncertainty the seeder gives to the state as
   * the prior of the fit and as the search window of the track finding: it may be wider than the error of the state.
   *
   * \par Quality
   * chi2 and ndf must come from sand::tracker::seeding::seed_quality(), and only from it, so that seeds of different
   * algorithms are comparable. ndf = number of hits - 6 is at least 1, so a seed has at least 7 hits. A seeder drops a
   * seed whose seed_quality() fails.
   */
  struct seed {
    tracker::state state; ///< On the plane of the most downstream wires, with its covariance
    std::size_t slice{0}; ///< Index of its slice in the sand::tracker::spill_slices of the job
    /// Keys of its hits in the `tracker_hits` store of the context, sorted, each once: exactly the hits of its chi2. A
    /// hit may belong to several seeds
    std::vector<tracker_hits_index> hits;
    double chi2{std::numeric_limits<double>::quiet_NaN()}; ///< chi2 of the hits, from seeding::seed_quality()
    int ndf{0}; ///< Number of hits minus 6, from seeding::seed_quality(); at least 1 in a valid seed
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, seed, seeds)
