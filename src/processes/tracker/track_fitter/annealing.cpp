#include "annealing.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace sand::tracker {

  namespace {

    // The steps of anneal(), defined below in this order

    void set_equal_weights(std::vector<fit_plane>& planes);

    /// Set the weights from the distance of the hits from a track; gives the largest change of a weight
    double update_weights(std::vector<fit_plane>& planes, const smoothed_track& track, double temperature,
                          double chi2_cut, const tracker_kalman& kalman);

  } // namespace

  smoothed_track anneal(std::vector<fit_plane>& planes, const state& start, const particle& particle,
                        double radiation_lengths, const annealing_settings& settings, const tracker_kalman& kalman) {
    auto const fit = [&](double temperature, const smoothed_track* reference) {
      return filter_and_smooth(planes, start, particle, radiation_lengths, temperature, reference, kalman);
    };
    set_equal_weights(planes);
    auto track = fit(settings.temperatures.front(), nullptr);
    for (std::size_t i = 1; track.failure.empty() && i < settings.temperatures.size(); ++i) {
      update_weights(planes, track, settings.temperatures[i], settings.chi2_cut, kalman);
      track = fit(settings.temperatures[i], &track);
    }
    double const last = settings.temperatures.back();
    for (int extra = 0; track.failure.empty(); ++extra) {
      double const change  = update_weights(planes, track, last, settings.chi2_cut, kalman);
      bool const converged = change <= settings.convergence_threshold;
      if (converged || extra == settings.max_iterations) {
        break;
      }
      track = fit(last, &track);
    }
    return track;
  }

  namespace {

    // ---- set_equal_weights()

    void set_equal_weights(std::vector<fit_plane>& planes) {
      for (auto& plane : planes) {
        for (auto& hit : plane.hits) {
          hit.weight_left  = 0.5;
          hit.weight_right = 0.5;
        }
      }
    }

    // ---- update_weights()

    /// How likely it is that the track passes on a side of a hit, compared with a hit at chi2_cut
    double likelihood(const fit_hit& hit, wire_side side, const state& at_wire, double temperature, double chi2_cut,
                      const tracker_kalman& kalman) {
      double const residual = hit.tdc - kalman.expected_tdc(at_wire, *hit.wire, sign(side)).value;
      double const chi2     = residual * residual / hit.variance;
      return std::exp((chi2_cut - chi2) / (2. * temperature));
    }

    /// Only the two sides of a hit compete: a track can cross two neighbouring cells of a plane, and then both hits are
    /// its own
    void set_weights(fit_hit& hit, const state& on_plane, double temperature, double chi2_cut,
                     const tracker_kalman& kalman) {
      double const left  = likelihood(hit, wire_side::left, on_plane, temperature, chi2_cut, kalman);
      double const right = likelihood(hit, wire_side::right, on_plane, temperature, chi2_cut, kalman);
      double const sum   = 1. + left + right; // 1 is the likelihood that the hit does not belong to the track
      hit.weight_left    = left / sum;
      hit.weight_right   = right / sum;
    }

    double largest_change(const fit_plane& before, const fit_plane& after) {
      double largest = 0.;
      for (std::size_t i = 0; i < before.hits.size(); ++i) {
        largest = std::max(largest, std::abs(after.hits[i].weight_left - before.hits[i].weight_left));
        largest = std::max(largest, std::abs(after.hits[i].weight_right - before.hits[i].weight_right));
      }
      return largest;
    }

    double update_weights(std::vector<fit_plane>& planes, const smoothed_track& track, double temperature,
                          double chi2_cut, const tracker_kalman& kalman) {
      double largest = 0.;
      for (std::size_t i = 0; i < planes.size(); ++i) {
        fit_plane const before = planes[i];
        for (auto& hit : planes[i].hits) {
          set_weights(hit, track.states[i], temperature, chi2_cut, kalman);
        }
        largest = std::max(largest, largest_change(before, planes[i]));
      }
      return largest;
    }

  } // namespace

} // namespace sand::tracker
