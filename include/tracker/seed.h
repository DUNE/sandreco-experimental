#pragma once

#include <common/data.h>
#include <tracker/hit.h>
#include <tracker/track.h>

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::seed
   *
   * \brief A track seed of the tracker: an initial state, with a wide covariance and the time of the track, for the
   *        track finding.
   *
   * Made by sand::tracker::seed_finder from three stations of one time window (docs/tracker/pattern_recognition.md,
   * section "Seeds"). It holds plain types only, as sand::tracker::track, and does not depend on the Kalman library.
   *
   * \par State
   * The state is given on the seed plane, at z, the most downstream wire plane of the hits of the seed (the last plane
   * of its most downstream station). The parameters and the covariance use the layout of sand::tracker::track: the
   * positions of sand::tracker::track::state_index (X, Y, TX, TY, QOP, T) in state, and the lower triangle by rows of
   * the same indices in covariance, at sand::tracker::track::covariance_index() (see cov() and set_cov()). The
   * direction of motion along z is z_direction; the seed finder assumes +1 (downstream) for now. The time T is the time
   * at which the particle crosses the seed plane, computed from the wires of the seed.
   *
   * \par Hits and stations
   * hits holds the keys of the hits of the seed in the `tracker_hits` store of the context, every wire of the groups
   * of its station points; a hit may belong to several seeds. stations holds its stations as indices in
   * sand::geoinfo::tracker_info::stations(), from upstream to downstream along z, and views the number of views of
   * the station point in each of them (3, or 2 for a point without a third view).
   *
   * \par Quality
   * - line_chi2: chi2 of the straight line through the three station points in the non-bending plane (1 degree of
   *   freedom). A circle through three points has no chi2 of its own: its quality is the fit of the wires below;
   * - chi2 and ndf: the least-squares fit of the TDC of the wires of the seed (drift times, signal propagation and
   *   time of flight, the measurement model of the Kalman fit), which refines the circle and gives the time; ndf is
   *   the number of wires minus the 6 parameters of the state;
   * - time_spread: rms of the times of the wires, each the crossing time at the seed plane that the measurement
   *   model gives for its TDC with the state of the seed [ns].
   *
   * \par Persistency
   * The seed is ROOT-streamable and is used as a collection in a context, sand::tracker::seeds (SAND_DATA_COLLECTION),
   * with a public id chosen in the configuration. The keys of the hits stream as plain integers and resolve against the
   * `tracker_hits` store of the same context.
   */
  struct seed {
    /// Plane of the state: the most downstream wire plane of the hits of the seed [mm]
    double z{std::numeric_limits<double>::quiet_NaN()};
    /// State on the plane z, indexed by sand::tracker::track::state_index: X, Y [mm], TX, TY, QOP [1/MeV], T [ns]
    std::array<double, track::state_size> state{track::nan_state()};
    /// Covariance of the state, lower triangle by rows of sand::tracker::track::state_index, element (i, j), i >= j, at
    /// i (i + 1) / 2 + j (see cov() and set_cov())
    std::array<double, track::covariance_size> covariance{track::nan_covariance()};
    int z_direction{+1};                  ///< Sign of p_z along the motion: +1 towards larger z, or -1
    std::size_t window{0};                ///< Index of the time window of the seed in the windows of its job
    std::vector<tracker_hits_index> hits; ///< Keys of the hits of the seed in the `tracker_hits` store of the context
    /// Stations of the seed, as indices in sand::geoinfo::tracker_info::stations(), from upstream to downstream
    std::vector<std::size_t> stations;
    std::vector<int> views; ///< Number of views of the station point in each station, in the order of stations
    double line_chi2{std::numeric_limits<double>::quiet_NaN()};   ///< chi2 of the line in the non-bending plane
    double chi2{std::numeric_limits<double>::quiet_NaN()};        ///< chi2 of the fit of the TDC of the wires
    int ndf{0};                                                   ///< Wires of the fit minus 6
    double time_spread{std::numeric_limits<double>::quiet_NaN()}; ///< rms of the times of the wires [ns]

    /// Element (i, j) of the covariance, in either order
    double cov(std::size_t i, std::size_t j) const { return covariance[track::covariance_index(i, j)]; }
    /// Set element (i, j) of the covariance, in either order
    void set_cov(std::size_t i, std::size_t j, double v) { covariance[track::covariance_index(i, j)] = v; }
  };

} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, seed, seeds)
