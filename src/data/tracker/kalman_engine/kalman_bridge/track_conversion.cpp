// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "track_conversion.hpp"
#include "hypothesis_summary.hpp"

#include <tracker_kalman/expected_measurement.hpp>

#include <array>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>

namespace sand::tracker::kalman {

  namespace {

    using tracker_track = sand::tracker::track;

    // The state of sand::tracker::track (include/tracker/track.h, enum track::state_index) is a file format; the
    // state of the fit is sand::tracker::state (include/tracker/state.h). They are defined apart on purpose, and must
    // describe the same parameters in the same order: checked here, the only place that sees both.

    /// The parameter of the Kalman state stored at each position of tracker::track::state
    struct state_parameter {
      tracker_track::state_index stored; ///< Position in tracker::track::state
      state::component kalman;           ///< Position in the Kalman state vector
    };
    constexpr state_parameter s_state_layout[] = {
        {tracker_track::X, state::X},   {tracker_track::Y, state::Y},     {tracker_track::TX, state::TX},
        {tracker_track::TY, state::TY}, {tracker_track::QOP, state::QOP}, {tracker_track::T, state::T},
    };

    /// Whether a position of tracker::track::state and one of the Kalman state are the same position
    constexpr bool same_position(tracker_track::state_index stored, state::component kalman) {
      return static_cast<std::size_t>(stored) == static_cast<std::size_t>(kalman);
    }

#define SAND_LAYOUT_MESSAGE                                                                                            \
  " (include/tracker/track.h and include/tracker/state.h): the Kalman state layout changed: update "                   \
  "tracker::track, a change of the file format, see the comment of tracker::track::state_index in "                    \
  "include/tracker/track.h"

    static_assert(tracker_track::state_size == state::s_dim,
                  "the size of the state of tracker::track is not the Kalman state::s_dim" SAND_LAYOUT_MESSAGE);
    static_assert(
        tracker_track::covariance_size == state::s_dim * (state::s_dim + 1) / 2,
        "the size of the covariance of tracker::track is not state::s_dim (state::s_dim + 1) / 2" SAND_LAYOUT_MESSAGE);
    static_assert(std::size(s_state_layout) == state::s_dim,
                  "the table of the state parameters does not list every parameter" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::X, state::X),
                  "x is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::Y, state::Y),
                  "y is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::TX, state::TX),
                  "tx is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::TY, state::TY),
                  "ty is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::QOP, state::QOP),
                  "q/p is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::T, state::T),
                  "t is not at the same position in both states" SAND_LAYOUT_MESSAGE);

#undef SAND_LAYOUT_MESSAGE

    tracker_track::wire_side to_wire_side(int side) {
      if (side == +1) {
        return tracker_track::wire_side::left;
      }
      if (side == -1) {
        return tracker_track::wire_side::right;
      }
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman: a candidate has side {}, not +1 or -1", side));
    }

    /// Position, in the order of the motion, of site k of a track whose sites are in the given order
    std::size_t motion_index(std::size_t k, std::size_t n, fit_direction order) {
      return order == fit_direction::along_motion ? k : n - 1 - k;
    }

    /// The sites and hits of trk in the order of the motion, without fit quantities
    tracker_track sites_only(const track& trk, int fit_hypothesis, z_direction motion, fit_direction order,
                             const sand::tracker::tracker_hits& hits) {
      tracker_track out;
      out.fit_hypothesis = stored_hypothesis(fit_hypothesis);
      out.direction   = to_tracker_direction(order);
      out.z_direction    = sign(motion);
      auto const n    = trk.sites.size();
      out.sites.resize(n);
      for (std::size_t k = 0; k < n; ++k) {
        auto const& in = trk.sites[k];
        auto& s        = out.sites[motion_index(k, n, order)];
        s.z            = in.z;
        for (auto const& c : in.candidates) {
          tracker_track::hit_on_track h;
          h.hit  = hits.key(c.id);
          h.side = to_wire_side(c.side);
          s.hits.push_back(h);
        }
      }
      return out;
    }

    /// The residual over its error, sqrt(V - H C H^T); NaN if V - H C H^T is not positive
    double pull(const state& s, const measurement_candidate& candidate, double residual) {
      auto const& calibration = candidate.calibration;
      auto const derivatives  = expected_tdc(s, *candidate.wire, candidate.side, calibration).derivatives;
      double const variance =
          calibration.time_resolution * calibration.time_resolution - ROOT::Math::Dot(derivatives, s.cov * derivatives);
      return variance > 0. ? residual / std::sqrt(variance) : std::numeric_limits<double>::quiet_NaN();
    }

  } // namespace

  double drift_radius(const state& s, const measurement_candidate& candidate) {
    auto const& calibration = candidate.calibration;
    double distance, along;
    detail::wire_distance(s.par, *candidate.wire, distance, along);
    return (candidate.tdc - s.t() - along / calibration.wire_velocity - calibration.t0) * calibration.drift_velocity;
  }

  tracker_track::fit_direction to_tracker_direction(fit_direction dir) {
    return dir == fit_direction::against_motion ? tracker_track::fit_direction::against_motion
                                                : tracker_track::fit_direction::along_motion;
  }

  tracker_track::fit_status to_tracker_status(daf_status status) {
    switch (status) {
    case daf_status::ok:
      return tracker_track::fit_status::ok;
    case daf_status::invalid_input:
      return tracker_track::fit_status::invalid_input;
    case daf_status::propagation_failed:
      return tracker_track::fit_status::propagation_failed;
    case daf_status::not_positive_definite:
      return tracker_track::fit_status::not_positive_definite;
    case daf_status::no_measurements:
      return tracker_track::fit_status::no_measurements;
    }
    UFW_EXCEPT(std::invalid_argument,
               fmt::format("sand::tracker::kalman::to_tracker_status: unknown status {}", static_cast<int>(status)));
  }

  tracker_track to_tracker_track(const track& trk, int fit_hypothesis, z_direction motion, fit_direction order,
                                 const sand::tracker::tracker_hits& hits) {
    return sites_only(trk, fit_hypothesis, motion, order, hits);
  }

  tracker_track to_tracker_track(const track& trk, const daf_outcome& outcome, int fit_hypothesis, z_direction motion,
                                 fit_direction dir, const sand::tracker::tracker_hits& hits) {
    tracker_track out = sites_only(trk, fit_hypothesis, motion, dir, hits);
    out.status        = to_tracker_status(outcome.status);
    if (outcome.ok() && trk.fit.direction != dir) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::to_tracker_track: the fit result is in the other direction");
    }
    out.hypotheses.push_back(hypothesis_summary(trk, outcome, out.fit_hypothesis));
    if (!outcome.ok()) {
      out.status_reason = outcome.reason;
      return out;
    }

    auto const& fit = trk.fit;
    auto const n    = trk.sites.size();
    if (fit.states.size() != n || fit.weights.size() != n || fit.residuals.size() != n) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::to_tracker_track: the fit result does not have one entry per site");
    }
    out.chi2 = fit.chi2;
    out.ndf  = fit.ndf;
    for (std::size_t k = 0; k < n; ++k) {
      auto const& in = trk.sites[k];
      auto const& st = fit.states[k];
      if (st.motion != motion) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::to_tracker_track: the direction of p_z of the fit is {}, not {}",
                               sign(st.motion), sign(motion)));
      }
      if (fit.weights[k].size() != in.candidates.size() || fit.residuals[k].size() != in.candidates.size()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::to_tracker_track: the fit result of site {} does not have one "
                               "weight and residual per candidate",
                               k));
      }
      auto& s = out.sites[motion_index(k, n, dir)];
      write_stored_state(st, s.state, s.covariance);
      for (std::size_t i = 0; i < in.candidates.size(); ++i) {
        auto const& c = in.candidates[i];
        auto& h       = s.hits[i];
        h.weight       = fit.weights[k][i];
        h.residual     = fit.residuals[k][i];
        h.drift_radius = drift_radius(st, c);
        h.pull         = pull(st, c, h.residual);
      }
    }
    return out;
  }

  void write_stored_state(const state& st, std::array<double, tracker_track::state_size>& values,
                          std::array<double, tracker_track::covariance_size>& covariance) {
    for (auto const& a : s_state_layout) {
      values[a.stored] = st.par[a.kalman];
      for (auto const& b : s_state_layout) {
        covariance[tracker_track::covariance_index(a.stored, b.stored)] = st.cov(a.kalman, b.kalman);
      }
    }
  }

  void read_stored_state(const std::array<double, tracker_track::state_size>& values,
                         const std::array<double, tracker_track::covariance_size>& covariance, state& st) {
    for (auto const& a : s_state_layout) {
      st.par[a.kalman] = values[a.stored];
      for (auto const& b : s_state_layout) {
        st.cov(a.kalman, b.kalman) = covariance[tracker_track::covariance_index(a.stored, b.stored)];
      }
    }
  }

} // namespace sand::tracker::kalman
