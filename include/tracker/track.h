#pragma once

#include <common/data.h>
#include <tracker/hit.h>

#include <ufw/utils.hpp>

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::track
   *
   * \brief A track of the tracker: the hits it uses, site by site along the motion, and the result of its fit.
   *
   * The reconstructed track of the tracker, as the track finder makes it and the Kalman fit completes it. It holds
   * plain types only: the Kalman library (engine layer, kalman/track_conversion.hpp) converts it to and from its own
   * sand::tracker::kalman::track, and this header does not depend on the library.
   *
   * \par Content
   * - pdg: particle hypothesis of the fit;
   * - direction: direction of the fit with respect to the motion (along it, or against it for a track that stops,
   *   see docs/kalman/daf.md, section "Fit direction"), and z_direction, the sign of p_z along the motion;
   * - status and reason: outcome of the fit; not_fitted for a track from the finder, before any fit;
   * - chi2 and ndf of the fit;
   * - sites: one per wire plane, ordered along the motion of the particle whatever the direction of the fit. Each
   *   site has its z, the smoothed state with its covariance, and its hits (hit_on_track).
   *
   * Every candidate measurement of the fit is a hit_on_track: a wire digit enters the fit twice, once per side, so
   * its hit appears twice in the site, with the two sides and their weights. The side the fit chose is the one with
   * the larger weight. Keeping both is what makes a refit from the stored track give the same result.
   *
   * \par Not fitted
   * A track from the finder has sites with hits and z, status not_fitted, and NaN in all the fit quantities: states,
   * covariances, chi2, ndf, and the drift radius, weight, residual and pull of its hits. A track whose fit failed has
   * the status of the failure, its reason, and the same NaN quantities.
   *
   * \par Persistency
   * The track is ROOT-streamable and is used as a collection in a context: sand::tracker::tracks
   * (SAND_DATA_COLLECTION), with a public id chosen in the configuration, so that a job can hold several collections
   * of tracks (for example the finder output and the fit output). The keys of the hits stream as plain integers and
   * resolve against the `tracker_hits` store of the same context.
   */
  struct track {
    /// Number of parameters of the state: (x, y, tx, ty, q/p, t)
    static constexpr std::size_t state_size = 6;
    /// Number of independent elements of the covariance of the state: its lower triangle
    static constexpr std::size_t covariance_size = state_size * (state_size + 1) / 2;

    /// Direction of the fit with respect to the motion of the particle (sand::tracker::kalman::fit_direction)
    enum class fit_direction : int {
      along_motion   = 0, ///< The filter ran along the motion
      against_motion = 1, ///< The filter ran against the motion, from the last site the particle crosses
    };

    /// Outcome of the fit: the values of sand::tracker::kalman::daf_status, and not_fitted
    enum class fit_status : int {
      not_fitted            = 0, ///< No fit yet (track from the finder): no fit quantities
      ok                    = 1, ///< The fit succeeded
      invalid_config        = 2, ///< The fit settings are not valid
      invalid_input         = 3, ///< Invalid input: hypothesis, sites, candidates, initial weights
      propagation_failed    = 4, ///< A propagation failed
      not_positive_definite = 5, ///< A covariance matrix lost positive definiteness
      no_measurements       = 6, ///< In a pass every candidate had a weight below the minimum
    };

    /// Side of the wire on which the track passes, seen from +z with the wire pointing from head to tail
    enum class wire_side : int {
      right = -1, ///< On the side of -(z x u), u the unit vector from head to tail
      left = +1, ///< On the side of z x u: the side +1 of the Kalman library (sign of the distance of closest approach)
    };

    /**
     * @brief One candidate measurement of a site: a hit with a left-right side, and what the fit says about it.
     *
     * The track-dependent content of a hit; the hit itself is in the `tracker_hits` store.
     */
    struct hit_on_track {
      tracker_hits_index hit;          ///< Key of the hit in the `tracker_hits` store of the context
      wire_side side{wire_side::left}; ///< Left-right hypothesis
      /// Drift radius resolved by the fit: drift velocity times (TDC - track time - L / v_w - t0), with the track
      /// time and the position L along the wire from the smoothed state [mm]; NaN if not fitted
      double drift_radius{std::numeric_limits<double>::quiet_NaN()};
      /// Weight of the deterministic annealing filter, in [0, 1]; NaN if not fitted
      double weight{std::numeric_limits<double>::quiet_NaN()};
      /// Measured minus predicted TDC on the smoothed state [ns]; NaN if not fitted
      double residual{std::numeric_limits<double>::quiet_NaN()};
      /// residual / sqrt(V - H C H^T): V the variance of the time measurement, C the smoothed covariance, H the
      /// derivative of the prediction. The pull of a measurement used with full weight; NaN if not fitted or if the
      /// variance is not positive
      double pull{std::numeric_limits<double>::quiet_NaN()};
    };

    /// One wire plane crossed by the track: its z, the smoothed state there and the hits.
    struct site {
      double z{std::numeric_limits<double>::quiet_NaN()}; ///< Plane [mm]
      /// Smoothed state (x [mm], y [mm], tx, ty, q/p [1/MeV], t [ns]) on the plane; NaN if not fitted
      std::array<double, state_size> state{nan_state()};
      /// Covariance of the state, lower triangle by rows: element (i, j), i >= j, at i (i + 1) / 2 + j (see
      /// covariance_index()); NaN if not fitted
      std::array<double, covariance_size> covariance{nan_covariance()};
      std::vector<hit_on_track> hits; ///< Candidate measurements on the plane, at least one

      /// Element (i, j) of the covariance, in either order
      double cov(std::size_t i, std::size_t j) const { return covariance[covariance_index(i, j)]; }
      /// Set element (i, j) of the covariance, in either order
      void set_cov(std::size_t i, std::size_t j, double v) { covariance[covariance_index(i, j)] = v; }
    };

    int pdg{0};                                            ///< PDG code of the particle hypothesis
    fit_direction direction{fit_direction::along_motion};  ///< Direction of the fit with respect to the motion
    int z_direction{+1};                                   ///< Sign of p_z along the motion: +1 towards larger z, or -1
    fit_status status{fit_status::not_fitted};             ///< Outcome of the fit
    std::string reason;                                    ///< Explanation of a failure of the fit; empty otherwise
    double chi2{std::numeric_limits<double>::quiet_NaN()}; ///< Filter chi2 of the fit; NaN if not fitted
    double ndf{std::numeric_limits<double>::quiet_NaN()};  ///< Sum of the weights minus 6; NaN if not fitted
    std::vector<site> sites;                               ///< Sites ordered along the motion of the particle

    /// Whether the fit succeeded, so that the fit quantities are valid
    bool fitted() const { return status == fit_status::ok; }

    /**
     * @brief Position of element (i, j) of the covariance in site::covariance, in either order.
     * @throws std::out_of_range if i or j is not below state_size
     */
    static std::size_t covariance_index(std::size_t i, std::size_t j) {
      if (i >= state_size || j >= state_size) {
        UFW_EXCEPT(std::out_of_range,
                   fmt::format("sand::tracker::track::covariance_index: index ({}, {}) beyond the state size {}", i, j,
                               state_size));
      }
      return i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i;
    }

    /// A state of NaN values: the state of a site that is not fitted
    static constexpr std::array<double, state_size> nan_state() {
      std::array<double, state_size> a{};
      for (auto& x : a) {
        x = std::numeric_limits<double>::quiet_NaN();
      }
      return a;
    }

    /// A covariance of NaN values: the covariance of a site that is not fitted
    static constexpr std::array<double, covariance_size> nan_covariance() {
      std::array<double, covariance_size> a{};
      for (auto& x : a) {
        x = std::numeric_limits<double>::quiet_NaN();
      }
      return a;
    }
  };

} // namespace sand::tracker

// The nested types get a ROOT streamer only when declared (see tracker/digi.h).
UFW_DECLARE_UNMANAGED_DATA(sand::tracker::track::hit_on_track)
UFW_DECLARE_UNMANAGED_DATA(sand::tracker::track::site)
SAND_DATA_COLLECTION(sand::tracker, track, tracks)
