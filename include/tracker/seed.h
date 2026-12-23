#pragma once

#include <common/data.h>
#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed
   *
   * \brief A track seed of the tracker: a state with its covariance and time on a plane, the hits it was made from,
   *        and its quality. The contract between any seeding algorithm and the Kalman fit.
   *
   * Any seeder can produce it and the Kalman fit consumes it without knowing the seeder
   * (sand::tracker::seeding::to_kalman_state()). Each seeder writes its own collection (sand::tracker::seeds, with a
   * public id of its configuration): the collection says which seeder made a seed. What is specific to an algorithm
   * (stations, station points, intermediate fits) stays inside it. It holds plain types only, as
   * sand::tracker::track, and does not depend on the Kalman library. See docs/tracker/pattern_recognition.md, section
   * "Seeds".
   *
   * \par State
   * - z [mm]: the plane of the state, a plane of constant global z. For the seeds of sand::tracker::seed_finder, the
   *   most downstream wire plane of the hits of the seed; any plane is allowed.
   * - state: the parameters on the plane z in the global frame of the geometry (x, y, z in mm), at the positions of
   *   sand::tracker::track::state_index: X, Y [mm] the position on the plane; TX = dx/dz, TY = dy/dz the slopes; QOP
   *   = q/p [1/MeV], q in units of e, 0 for a straight seed; T [ns] the time at which the particle crosses the plane
   *   z. The time on another plane follows with the time of flight at beta = 1
   *   (sand::tracker::seeding::s_seed_time_hypothesis).
   * - covariance: the covariance of state, lower triangle by rows of the same indices, element (i, j) at
   *   sand::tracker::track::covariance_index(i, j) (see cov() and set_cov()), in the units of the parameters. It is
   *   the uncertainty the seeder gives to the state as the prior of the fit and as the search window of the track
   *   finding: it may be wider than the error of the state, and need not be diagonal.
   * - z_direction: the sign of p_z, +1 for a particle moving towards larger z, -1 otherwise.
   *
   * \par Window and hits
   * - window: the index of the time window of the seed in the time windows of its job (sand::reco::timeranges of
   *   sand::tracker::spill_slicer).
   * - hits: the keys of the hits of the seed in the `tracker_hits` store of the context, sorted, each once: exactly
   *   the hits its chi2 is computed on. A hit may belong to several seeds.
   *
   * \par Quality
   * - chi2 and ndf must come from sand::tracker::seeding::seed_quality(), and only from it: the chi2 of the hits of
   *   the seed with the measurement model and variance of the Kalman fit, the state taken as exact (no state
   *   covariance, no multiple scattering), ndf = number of hits - 6. ndf >= 1, so a seed has at least 7 hits. A
   *   seeder keeps its own fit quantities for its search and publishes the result of seed_quality(), so that seeds of
   *   different algorithms are comparable. A seeder drops a seed whose seed_quality() fails (its status is not ok).
   *
   * \par Persistency
   * The seed is ROOT-streamable and is used as a collection in a context, sand::tracker::seeds (SAND_DATA_COLLECTION),
   * with a public id chosen in the configuration. The keys of the hits stream as plain integers and resolve against the
   * `tracker_hits` store of the same context.
   */
  struct seed {
    /// Plane of the state [mm]
    double z{std::numeric_limits<double>::quiet_NaN()};
    /// State on the plane z, indexed by sand::tracker::track::state_index: X, Y [mm], TX, TY, QOP [1/MeV], T [ns]
    std::array<double, track::state_size> state{track::nan_state()};
    /// Covariance of the state, lower triangle by rows of sand::tracker::track::state_index, element (i, j), i >= j, at
    /// i (i + 1) / 2 + j (see cov() and set_cov())
    std::array<double, track::covariance_size> covariance{track::nan_covariance()};
    int z_direction{+1};                  ///< Sign of p_z along the motion: +1 towards larger z, or -1
    std::size_t window{0};                ///< Index of the time window of the seed in the windows of its job
    std::vector<tracker_hits_index> hits; ///< Keys of the hits of the seed in the `tracker_hits` store, sorted
    double chi2{std::numeric_limits<double>::quiet_NaN()}; ///< chi2 of the hits, from seeding::seed_quality()
    int ndf{0}; ///< Number of hits minus 6, from seeding::seed_quality(); at least 1 in a valid seed

    /// Element (i, j) of the covariance, in either order
    double cov(std::size_t i, std::size_t j) const { return covariance[track::covariance_index(i, j)]; }
    /// Set element (i, j) of the covariance, in either order
    void set_cov(std::size_t i, std::size_t j, double v) { covariance[track::covariance_index(i, j)] = v; }
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, seed, seeds)
