#include <mc_truth/energy_loss.hpp>

#include <cmath>
#include <limits>

namespace sand::tracker::mc_truth {

  double energy_loss_fraction(double p_a, double p_b, double mass) {
    double const e_a = std::hypot(p_a, mass);
    double const e_b = std::hypot(p_b, mass);
    return (e_a - e_b) / e_a;
  }

  double radiated_fraction(const std::vector<emitted_photon>& photons, double t_a, double t_b, double threshold,
                           double energy_a) {
    if (!(energy_a > 0.) || std::isnan(t_a) || std::isnan(t_b)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    double sum = 0.;
    for (auto const& g : photons) {
      if (g.time >= t_a && g.time <= t_b && g.energy >= threshold) {
        sum += g.energy;
      }
    }
    return sum / energy_a;
  }

} // namespace sand::tracker::mc_truth
