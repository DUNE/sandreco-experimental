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
   * - fit_hypothesis: PDG code of the mass hypothesis of the fit, always positive (13, 211, 321, 2212); the sign of
   *   the charge is the sign of q/p in the states;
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
    /**
     * @brief Parameters of the state of a site, as positions in site::state; state_size is their number.
     *
     * The parametrisation of the Kalman library (src/data/tracker/kalman/state.hpp, docs/kalman/conventions.md,
     * section "State x and covariance C"), with the same names and order as its enum par, on the plane of the site:
     * - X, Y: position on the plane [mm];
     * - TX, TY: slopes dx/dz and dy/dz;
     * - QOP: charge over momentum q/p [1/MeV], charge in units of e (the momentum is |q| / |q/p|);
     * - T: time at which the particle crosses the plane [ns].
     * Global ND coordinates; the direction of motion along z is z_direction.
     *
     * The layout is part of the file format. Changing it (size, order, meaning or units of a parameter) changes the
     * format of every file with tracks: it needs an explicit decision, a new ROOT class version of tracker::track and
     * a note in the merge request. The sandreco types have no ROOT class version of their own yet (ROOT tells their
     * layouts apart by the checksum of the streamer info), so that change has to introduce one. The conversions
     * (kalman/track_conversion.cpp) check at compile time that this layout is the one of the Kalman state: a change
     * of the Kalman state stops the build there, it does not change this format silently.
     */
    enum state_index : std::size_t { X = 0, Y = 1, TX = 2, TY = 3, QOP = 4, T = 5, state_size = 6 };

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
      /// Smoothed state on the plane, indexed by state_index (X, Y [mm], TX, TY, QOP [1/MeV], T [ns]); NaN if not
      /// fitted
      std::array<double, state_size> state{nan_state()};
      /// Covariance of the state, lower triangle by rows of state_index: element (i, j), i >= j, at i (i + 1) / 2 + j
      /// (see covariance_index(), cov() and set_cov()); NaN if not fitted
      std::array<double, covariance_size> covariance{nan_covariance()};
      std::vector<hit_on_track> hits; ///< Candidate measurements on the plane, at least one

      /// Element (i, j) of the covariance, in either order
      double cov(std::size_t i, std::size_t j) const { return covariance[covariance_index(i, j)]; }
      /// Set element (i, j) of the covariance, in either order
      void set_cov(std::size_t i, std::size_t j, double v) { covariance[covariance_index(i, j)] = v; }
    };

    /// PDG code of the mass hypothesis of the fit stored in the sites, always positive: 13 muon, 211 pion, 321 kaon,
    /// 2212 proton. A condition of the fit, not an identification; the sign of the charge is the sign of q/p. Zero
    /// (the default) or negative is not valid
    int fit_hypothesis{0};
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
                               static_cast<std::size_t>(state_size)));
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
