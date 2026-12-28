#include "material_step.hpp"

#include <cmath>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  double layer_path_length(const sand::material_layer& l, double tx, double ty) {
    return l.thickness * std::sqrt(1. + tx * tx + ty * ty);
  }

  namespace {

    // Near the end of the range the explicit start overshoots and the iteration converges slowly, with a contraction
    // factor of about 0.56: at most 126 iterations in the 1.5e8 material steps of the fits of all the 20 gun samples
    // (stopping protons of 100 and 200 MeV), and 126 also for a proton that stops just beyond a graphite layer, the
    // worst case found. The maximum is safely above them; if it is ever reached the step fails as for a particle that
    // stops, and a Newton step with the derivative of dE/dx already computed for the Jacobian is the remedy.
    constexpr int s_max_midpoint_iterations = 200;   // maximum number of iterations
    constexpr double s_midpoint_tolerance   = 1e-14; // largest change of the energy at convergence, relative

    double momentum(double energy, double mass) { return std::sqrt(energy * energy - mass * mass); }

    // dE/dx at an energy [MeV/mm]; not positive for a particle that has stopped
    double energy_loss_rate(double energy, const sand::particle& particle, const sand::material_layer& layer) {
      if (energy <= particle.mass) {
        return -1.;
      }
      return bethe_bloch(momentum(energy, particle.mass), particle, layer);
    }

    // Below its range of validity the Bethe-Bloch formula is not positive: the particle stops
    bool is_moving(double rate) { return rate > 0. && std::isfinite(rate); }

    // d(q/p)/dE, with the signed charge
    double qop_energy_derivative(double charge, double energy, double momentum) {
      return -charge * energy / (momentum * momentum * momentum);
    }

  } // namespace

  std::optional<double> detail::midpoint_iteration(double energy_before, const sand::particle& particle,
                                                   const sand::material_layer& layer, double length, int loss_sign,
                                                   int max_iterations) {
    double const first_rate = energy_loss_rate(energy_before, particle, layer);
    if (!is_moving(first_rate)) {
      return std::nullopt;
    }
    double energy_after = energy_before - loss_sign * length * first_rate;
    for (int iteration = 0; iteration < max_iterations; ++iteration) {
      double const rate = energy_loss_rate(0.5 * (energy_before + energy_after), particle, layer);
      if (!is_moving(rate) || energy_after <= particle.mass) {
        return std::nullopt;
      }
      double const next    = energy_before - loss_sign * length * rate;
      bool const converged = std::abs(next - energy_after) < s_midpoint_tolerance * energy_before;
      energy_after         = next;
      if (converged) {
        return energy_after > particle.mass ? std::optional<double>(energy_after) : std::nullopt;
      }
    }
    UFW_DEBUG("sand::tracker::kalman: the implicit-midpoint iteration of the energy loss did not converge in {} "
              "iterations (E = {} MeV, path {} mm in {}, loss sign {}): no result, as for a particle that stops",
              max_iterations, energy_before, length, layer.material.name, loss_sign);
    return std::nullopt;
  }

  namespace {

    // A particle in a layer. The loss, its fluctuations and the scattering are taken at the middle energy, the same in
    // the two directions, so that a forward and a backward step are inverse to each other.
    struct layer_crossing {
      double charge;        // signed as q/p [e]
      double length;        // path in the material [mm]
      int loss_sign;        // +1 to lose energy, -1 to gain it
      double energy_before; // [MeV]
      double energy_middle;
      double energy_after;
      double rate; // dE/dx at the middle energy [MeV/mm]
    };

    // The crossing of a layer, or nothing if the particle stops in it
    std::optional<layer_crossing> cross_layer(double qop, const sand::particle& particle,
                                              const sand::material_layer& layer, double length, int loss_sign) {
      double const absolute_charge = std::abs(particle.charge);
      double const momentum_before = absolute_charge / std::abs(qop);
      double const energy_before   = std::sqrt(momentum_before * momentum_before + particle.mass * particle.mass);
      auto const energy_after =
          detail::midpoint_iteration(energy_before, particle, layer, length, loss_sign, s_max_midpoint_iterations);
      if (!energy_after) {
        return std::nullopt;
      }
      double const energy_middle = 0.5 * (energy_before + *energy_after);
      double const rate          = energy_loss_rate(energy_middle, particle, layer);
      if (!is_moving(rate)) {
        return std::nullopt;
      }
      return layer_crossing{qop > 0 ? absolute_charge : -absolute_charge,
                            length,
                            loss_sign,
                            energy_before,
                            energy_middle,
                            *energy_after,
                            rate};
    }

    // The Jacobian is the identity but for the q/p row: the energy after the layer depends on the energy before it and,
    // through the path in the material, on the slopes
    state::matrix_t step_jacobian(const state::vector_t& par, const layer_crossing& crossing,
                                  const sand::particle& particle, const sand::material_layer& layer) {
      double const middle = crossing.energy_middle;
      // d(dE/dx)/dE by central differences, with a step relative to the kinetic energy
      double const step = 1e-4 * (middle - particle.mass);
      double const rate_derivative =
          (energy_loss_rate(middle + step, particle, layer) - energy_loss_rate(middle - step, particle, layer))
          / (2. * step);
      double const change          = 0.5 * crossing.loss_sign * crossing.length * rate_derivative;
      double const after_to_before = (1. - change) / (1. + change);                       // dE1/dE0
      double const after_to_length = -crossing.loss_sign * crossing.rate / (1. + change); // dE1/dL

      double const before = std::abs(crossing.charge) / std::abs(par[state::QOP]); // momentum
      double const after  = momentum(crossing.energy_after, particle.mass);
      double const qop_to_length =
          qop_energy_derivative(crossing.charge, crossing.energy_after, after) * after_to_length;
      double const tx = par[state::TX], ty = par[state::TY];
      double const slope_norm = std::sqrt(1. + tx * tx + ty * ty);

      state::matrix_t jacobian         = ROOT::Math::SMatrixIdentity();
      jacobian(state::QOP, state::QOP) = (crossing.energy_after * before * before * before)
                                       / (crossing.energy_before * after * after * after) * after_to_before;
      jacobian(state::QOP, state::TX)  = qop_to_length * layer.thickness * tx / slope_norm;
      jacobian(state::QOP, state::TY)  = qop_to_length * layer.thickness * ty / slope_norm;
      return jacobian;
    }

    // Multiple scattering on the slopes, and the fluctuations of the energy loss on q/p:
    // var(q/p) = (d(q/p)/dE)^2 var(E)
    state::sym_matrix_t step_noise(const state::vector_t& par, const layer_crossing& crossing,
                                   const sand::particle& particle, const sand::material_layer& layer,
                                   double traversed_radiation_lengths) {
      double const middle_momentum = momentum(crossing.energy_middle, particle.mass);
      double const theta = highland_theta0(middle_momentum, particle, crossing.length, layer.material.radiation_length,
                                           traversed_radiation_lengths);
      state::sym_matrix_t noise = scattering_noise(theta, par[state::TX], par[state::TY]);
      double const derivative   = qop_energy_derivative(crossing.charge, crossing.energy_middle, middle_momentum);
      noise(state::QOP, state::QOP) =
          derivative * derivative * bohr_energy_variance(middle_momentum, particle, layer, crossing.length);
      return noise;
    }

  } // namespace

  std::optional<material_effects> material_step(const state::vector_t& par, const sand::material_layer& layer,
                                                const sand::particle& particle, int loss_sign,
                                                double traversed_radiation_lengths) {
    reject_electron(particle, "sand::tracker::kalman::material_step");
    check_traversed_radiation_lengths(traversed_radiation_lengths, "sand::tracker::kalman::material_step");
    double const length = layer_path_length(layer, par[state::TX], par[state::TY]);
    // With infinite momentum there is neither energy loss nor scattering
    if (par[state::QOP] == 0. || length <= 0.) {
      return material_effects{par, ROOT::Math::SMatrixIdentity(), {}};
    }
    auto const crossing = cross_layer(par[state::QOP], particle, layer, length, loss_sign);
    if (!crossing) {
      return std::nullopt;
    }
    material_effects effects{par, step_jacobian(par, *crossing, particle, layer),
                             step_noise(par, *crossing, particle, layer, traversed_radiation_lengths)};
    effects.par[state::QOP] = crossing->charge / momentum(crossing->energy_after, particle.mass);
    return effects;
  }

} // namespace sand::tracker::kalman
