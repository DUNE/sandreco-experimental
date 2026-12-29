#include "multiple_scattering.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  double highland_theta0(double p, const sand::particle& particle, double length, double x0,
                         double traversed_radiation_lengths) {
    if (length <= 0. || p <= 0. || !std::isfinite(p)) {
      return 0.;
    }
    double const z    = std::abs(particle.charge);
    double const beta = p / std::sqrt(p * p + particle.mass * particle.mass);
    double const t    = length / x0;
    // The logarithm on the radiation lengths traversed by the track, at least this layer: with T <= t, the formula of
    // the layer alone
    double const big_t = std::max(traversed_radiation_lengths, t);
    double const corr  = 1. + s_highland_log_coefficient * std::log(big_t * z * z / (beta * beta));
    return std::max(0., s_highland_e0 / (beta * p) * z * std::sqrt(t) * corr);
  }

  void check_traversed_radiation_lengths(double traversed_radiation_lengths, const char* caller) {
    // Written with ! so that NaN is rejected too
    if (!(traversed_radiation_lengths >= 0.) || !std::isfinite(traversed_radiation_lengths)) {
      UFW_EXCEPT(
          std::invalid_argument,
          fmt::format("{}: the traversed radiation lengths for the Highland formula must be zero or positive and "
                      "finite, got {}",
                      caller, traversed_radiation_lengths));
    }
  }

  state::sym_matrix_t scattering_noise(double theta0, double tx, double ty) {
    double const n2 = 1. + tx * tx + ty * ty;
    double const t2 = theta0 * theta0 * n2;
    state::sym_matrix_t q;
    q(state::TX, state::TX) = t2 * (1. + tx * tx);
    q(state::TY, state::TY) = t2 * (1. + ty * ty);
    q(state::TX, state::TY) = t2 * tx * ty;
    return q;
  }

} // namespace sand::tracker::kalman
