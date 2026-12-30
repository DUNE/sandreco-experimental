#include "filter_and_smooth.hpp"

#include <kalman_engine/kalman/smoother.hpp>
#include <tracker_kalman/update.hpp>

#include <ufw/utils.hpp>

#include <Math/CholeskyDecomp.h>

#include <cmath>
#include <optional>
#include <utility>

namespace sand::tracker {

  namespace {

    /// A side with a smaller weight is left out: its hit would change nothing
    constexpr double s_least_weight = 0.001;

    /// The result of the filter: what the smoother needs of each plane
    struct filtered_track {
      std::vector<kalman::filter_step> steps;
      double chi2;
      std::string failure;
    };

    // The steps of filter_and_smooth(), defined below in this order

    bool has_hits_to_use(const std::vector<fit_plane>& planes);

    filtered_track filter(const std::vector<fit_plane>& planes, const state& start, const particle& particle,
                          double radiation_lengths, double variance_scale, const smoothed_track* reference,
                          const tracker_kalman& kalman);

    /// Whether a covariance is one: rounding can spoil it
    bool is_positive_definite(const state::sym_matrix_t& covariance);

    smoothed_track failed(std::string failure) { return {{}, 0., std::move(failure)}; }

  } // namespace

  smoothed_track filter_and_smooth(const std::vector<fit_plane>& planes, const state& start, const particle& particle,
                                   double radiation_lengths, double variance_scale, const smoothed_track* reference,
                                   const tracker_kalman& kalman) {
    if (!has_hits_to_use(planes)) {
      return failed("no hit with a weight");
    }
    auto const filtered = filter(planes, start, particle, radiation_lengths, variance_scale, reference, kalman);
    if (!filtered.failure.empty()) {
      return failed(filtered.failure);
    }
    auto const states = kalman::smooth(filtered.steps);
    if (!states) {
      return failed(fmt::format("smoother from z = {:.1f} mm: a covariance has no inverse", planes.back().z));
    }
    for (auto const& smoothed : *states) {
      if (!is_positive_definite(smoothed.cov)) {
        return failed(fmt::format("smoother at z = {:.1f} mm: covariance not positive definite", smoothed.z));
      }
    }
    return {*states, filtered.chi2, {}};
  }

  namespace {

    // ---- has_hits_to_use()

    bool has_hits_to_use(const std::vector<fit_plane>& planes) {
      for (auto const& plane : planes) {
        for (auto const& hit : plane.hits) {
          if (hit.weight_left > s_least_weight || hit.weight_right > s_least_weight) {
            return true;
          }
        }
      }
      return false;
    }

    // ---- filter()

    /// The state on another plane. The propagation is exact for the state with the parameters of the reference, and
    /// linear in the distance from it
    std::optional<kalman::propagation> propagate(const state& from, const state& reference, double z,
                                                 const particle& particle, double radiation_lengths,
                                                 const tracker_kalman& kalman) {
      state on_reference = from;
      on_reference.par   = reference.par;
      auto moved         = kalman.propagate_to_plane(on_reference, z, particle, radiation_lengths);
      if (moved) {
        moved->state.par += moved->jacobian * (from.par - reference.par);
      }
      return moved;
    }

    /// The TDC expected for a state, linear in the distance of the state from the reference
    kalman::expected_measurement expected_tdc(const state& at_wire, const state& reference,
                                              const geoinfo::tracker_info::wire& wire, wire_side side,
                                              const tracker_kalman& kalman) {
      auto expected = kalman.expected_tdc(reference, wire, sign(side));
      expected.value += ROOT::Math::Dot(expected.derivatives, at_wire.par - reference.par);
      return expected;
    }

    /// Update the state and the chi2 with the two sides of a hit, as two measurements
    void add_hit(state& at_wire, double& chi2, const fit_hit& hit, const state& reference, double variance_scale,
                 const tracker_kalman& kalman) {
      for (wire_side const side : {wire_side::left, wire_side::right}) {
        double const weight = hit.weight(side);
        if (weight <= s_least_weight) {
          continue;
        }
        auto const expected         = expected_tdc(at_wire, reference, *hit.wire, side, kalman);
        double const residual       = hit.tdc - expected.value;
        double const state_variance = ROOT::Math::Dot(expected.derivatives, at_wire.cov * expected.derivatives);
        chi2 += weight * residual * residual / (hit.variance + state_variance);
        at_wire = kalman::update(at_wire, expected, {hit.tdc, variance_scale * hit.variance / weight});
      }
    }

    filtered_track filter(const std::vector<fit_plane>& planes, const state& start, const particle& particle,
                          double radiation_lengths, double variance_scale, const smoothed_track* reference,
                          const tracker_kalman& kalman) {
      filtered_track track{{}, 0., {}};
      kalman::propagation predicted{start, ROOT::Math::SMatrixIdentity()};
      for (std::size_t i = 0; i < planes.size(); ++i) {
        double const z = planes[i].z;
        if (i > 0) {
          auto const& previous = track.steps.back().filtered;
          auto const moved     = propagate(previous, reference ? reference->states[i - 1] : previous, z, particle,
                                           radiation_lengths, kalman);
          if (!moved) {
            track.failure = fmt::format("propagation to z = {:.1f} mm", z);
            return track;
          }
          predicted = *moved;
        }
        state filtered = predicted.state;
        for (auto const& hit : planes[i].hits) {
          add_hit(filtered, track.chi2, hit, reference ? reference->states[i] : predicted.state, variance_scale,
                  kalman);
        }
        if (!is_positive_definite(filtered.cov)) {
          track.failure = fmt::format("filter at z = {:.1f} mm: covariance not positive definite", z);
          return track;
        }
        track.steps.push_back({predicted.state, filtered, predicted.jacobian});
      }
      return track;
    }

    // ---- is_positive_definite()

    bool is_positive_definite(const state::sym_matrix_t& covariance) {
      for (double const element : covariance) {
        if (!std::isfinite(element)) {
          return false; // the decomposition does not notice a NaN
        }
      }
      return ROOT::Math::CholeskyDecomp<double, state::s_dim>(covariance).ok();
    }

  } // namespace

} // namespace sand::tracker
