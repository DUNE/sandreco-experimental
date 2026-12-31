#pragma once

#include <known_track.hpp>

#include <fit_plane.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

/**
 * @file known_planes.hpp
 * @brief The planes of a fit with the hits of a known track, for the tests of the track fitter.
 */

namespace sand::test {

  /// Eight stations: a track of the length that the momentum needs
  inline std::vector<std::size_t> const long_track{1, 2, 3, 4, 5, 6, 7, 8};

  /// The planes against the motion of a track that goes downstream, as the fit wants them; one hit on each, no weights
  inline std::vector<tracker::fit_plane> planes_of(const std::vector<tracker::kalman::located_hit>& hits) {
    std::vector<tracker::fit_plane> planes;
    for (auto const& hit : hits) {
      double const sigma = hit.calibration.time_resolution;
      planes.push_back({hit.wire->z(), {{{}, hit.wire, hit.tdc, sigma * sigma, 0., 0.}}});
    }
    std::reverse(planes.begin(), planes.end());
    return planes;
  }

  /// The true side of the wire of the only hit of a plane
  inline tracker::wire_side true_side(const tracker::fit_plane& plane, const tracker::state& track,
                                      const particle& particle = pion) {
    auto const on_plane = at_plane(track, plane.z, particle);
    return static_cast<tracker::wire_side>(tracker::kalman::wire_side(on_plane, *plane.hits.front().wire));
  }

  /// A start on the first plane of the fit, wide enough not to pull the track
  inline tracker::state wide_start(const tracker::state& at_first_plane) {
    using tracker::state;
    state start            = at_first_plane;
    start.cov              = state::sym_matrix_t{};
    double const sigma_qop = 5. * std::abs(start.qop());
    state::vector_t const sigma(1000., 1000., 5., 5., sigma_qop, 2000.);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      start.cov(i, i) = sigma[i] * sigma[i];
    }
    return start;
  }

  /// The start of a candidate: wrong by some of its errors, those of sand::tracker::ideal_candidates
  inline tracker::state moved_start(const tracker::state& at_first_plane, const tracker::state::vector_t& in_sigmas) {
    using tracker::state;
    state start = at_first_plane;
    start.cov   = state::sym_matrix_t{};
    state::vector_t const sigma(1., 1., 0.01, 0.01, 0.1 * std::abs(start.qop()), 2.);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      start.par[i] += in_sigmas[i] * sigma[i];
      start.cov(i, i) = sigma[i] * sigma[i];
    }
    return start;
  }

  /// The difference of a parameter from the truth, over its error
  inline double pull(const tracker::state& fitted, const tracker::state& truth, unsigned int i) {
    return (fitted.par[i] - truth.par[i]) / std::sqrt(fitted.cov(i, i));
  }

} // namespace sand::test
