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
   * Any plane is allowed: the seeds of sand::tracker::seed_finder are at the mean z of their most downstream wires. The
   * covariance is the prior of the fit and the search window of the track finding.
   *
   * \par Quality
   * chi2 is that of the state propagated to the wires of the hits, against their TDCs, with the resolution of the
   * calibration. ndf, the number of hits minus 6, is at least 1.
   */
  struct seed {
    tracker::state state; ///< With its covariance
    std::size_t slice{0}; ///< Index of its slice in the sand::tracker::spill_slices of the job
    /// Keys of its hits in the `tracker_hits` store of the context, sorted, each once: exactly the hits of its chi2. A
    /// hit may belong to several seeds
    std::vector<tracker_hits_index> hits;
    double chi2{std::numeric_limits<double>::quiet_NaN()}; ///< chi2 of the hits
    int ndf{0};                                            ///< Number of hits minus 6; at least 1 in a valid seed
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, seed, seeds)
