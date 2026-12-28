#include "propagator.hpp"

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  std::optional<std::string> check(const propagator_config& cfg) {
    namespace su = sand::utils;
    return su::first({su::number("propagator.max_step", cfg.max_step, 0., false),
                      su::number("propagator.max_slope", cfg.max_slope, 0., false)});
  }

  namespace detail {

    void derivatives(const state::vector_t& s, int sigma, const sand::particle& particle, const sand::dir_3d& b,
                     state::vector_t& f, state::matrix_t& A) {
      double const tx = s[state::TX], ty = s[state::TY], q = s[state::QOP];
      double const nv = std::sqrt(1. + tx * tx + ty * ty); // |v|, v = (tx, ty, 1)
      double const ax = tx * ty * b.x() - (1. + tx * tx) * b.y() + ty * b.z();
      double const ay = (1. + ty * ty) * b.x() - tx * ty * b.y() - tx * b.z();
      double const mq = particle.mass / std::abs(particle.charge); // m/|q|: 1/beta = sqrt(1 + m^2/p^2), p = |q|/|q/p|
      double const g  = std::sqrt(1. + mq * mq * q * q); // 1/beta
      double const kq = sigma * s_kappa * q;

      f[state::X]   = tx;
      f[state::Y]   = ty;
      f[state::TX]  = kq * nv * ax;
      f[state::TY]  = kq * nv * ay;
      f[state::QOP] = 0.;
      f[state::T]   = sigma * nv * g / CLHEP::c_light; // q/p = 0 gives 1/beta = 1: no dependence on the hypothesis

      double const dax_dtx = ty * b.x() - 2. * tx * b.y();
      double const dax_dty = tx * b.x() + b.z();
      double const day_dtx = -ty * b.y() - b.z();
      double const day_dty = 2. * ty * b.x() - tx * b.y();

      A                        = state::matrix_t();
      A(state::X, state::TX)   = 1.;
      A(state::Y, state::TY)   = 1.;
      A(state::TX, state::TX)  = kq * (tx / nv * ax + nv * dax_dtx);
      A(state::TX, state::TY)  = kq * (ty / nv * ax + nv * dax_dty);
      A(state::TX, state::QOP) = sigma * s_kappa * nv * ax;
      A(state::TY, state::TX)  = kq * (tx / nv * ay + nv * day_dtx);
      A(state::TY, state::TY)  = kq * (ty / nv * ay + nv * day_dty);
      A(state::TY, state::QOP) = sigma * s_kappa * nv * ay;
      A(state::T, state::TX)   = sigma * tx / nv * g / CLHEP::c_light;
      A(state::T, state::TY)   = sigma * ty / nv * g / CLHEP::c_light;
      A(state::T, state::QOP)  = sigma * nv * (mq * mq * q / g) / CLHEP::c_light;
    }

  } // namespace detail

  std::optional<propagation_result> propagate(const state& in, double z_target, const sand::particle& particle,
                                              const sand::magnetic_field& field, const propagator_config& cfg) {
    propagation_result res;
    res.F           = ROOT::Math::SMatrixIdentity();
    state::vector_t s = in.par;
    double z        = in.z;
    double const L  = z_target - z;
    int const nst   = std::max(1, static_cast<int>(std::ceil(std::abs(L) / cfg.max_step)));
    double const h  = L / nst;
    int const sigma = in.direction; // sign of p_z

    // Stage i (notation of docs/kalman/propagation.md): the field b_i is read at the position of the stage state,
    // f_i (phi_i in that page) and A_i are evaluated there, and J_i is the matching stage of the Jacobian. Reading the
    // field at every stage makes the scheme a true RK4 in a non-uniform field too; the field gradients are still
    // neglected in A_i.
    state::vector_t f1, f2, f3, f4;
    state::matrix_t A1, A2, A3, A4;
    for (int i = 0; i < nst; ++i) {
      auto const b1 = field.at(sand::pos_3d(s[state::X], s[state::Y], z));
      detail::derivatives(s, sigma, particle, b1, f1, A1);
      state::matrix_t const J1 = A1 * res.F;

      state::vector_t const s2 = s + 0.5 * h * f1;
      auto const b2            = field.at(sand::pos_3d(s2[state::X], s2[state::Y], z + 0.5 * h));
      detail::derivatives(s2, sigma, particle, b2, f2, A2);
      state::matrix_t const J2 = A2 * (res.F + 0.5 * h * J1);

      state::vector_t const s3 = s + 0.5 * h * f2;
      auto const b3            = field.at(sand::pos_3d(s3[state::X], s3[state::Y], z + 0.5 * h));
      detail::derivatives(s3, sigma, particle, b3, f3, A3);
      state::matrix_t const J3 = A3 * (res.F + 0.5 * h * J2);

      state::vector_t const s4 = s + h * f3;
      auto const b4            = field.at(sand::pos_3d(s4[state::X], s4[state::Y], z + h));
      detail::derivatives(s4, sigma, particle, b4, f4, A4);
      state::matrix_t const J4 = A4 * (res.F + h * J3);

      s += h / 6. * (f1 + 2. * f2 + 2. * f3 + f4);
      res.F += h / 6. * (J1 + 2. * J2 + 2. * J3 + J4);
      z += h;

      if (std::abs(s[state::TX]) > cfg.max_slope || std::abs(s[state::TY]) > cfg.max_slope) {
        return std::nullopt;
      }
    }

    res.out.z         = z_target;
    res.out.par       = s;
    res.out.direction = sigma;
    res.out.cov       = ROOT::Math::Similarity(res.F, in.cov);
    return res;
  }

  std::optional<propagation_result> propagate(const state& in, double z_target, const sand::particle& particle,
                                              const sand::magnetic_field& field, const sand::material_model& material,
                                              double traversed_radiation_lengths, const propagator_config& cfg) {
    // Before any computation, whether layers are crossed or not: the result must not depend on the material found
    reject_electron(particle, "sand::tracker::kalman::propagate");
    check_traversed_radiation_lengths(traversed_radiation_lengths, "sand::tracker::kalman::propagate");
    auto const layers = material.crossed_layers(in.position(), direction_of_motion(in), z_target);
    if (layers.empty()) {
      return propagate(in, z_target, particle, field, cfg);
    }
    int const loss_sign = energy_loss_sign(in.direction, in.z, z_target);

    propagation_result res;
    res.F     = ROOT::Math::SMatrixIdentity();
    state cur = in;
    for (auto const& l : layers) {
      auto const seg = propagate(cur, l.z, particle, field, cfg);
      if (!seg) {
        return std::nullopt;
      }
      auto const mat = material_step(seg->out.par, l, particle, loss_sign, traversed_radiation_lengths);
      if (!mat) {
        return std::nullopt;
      }
      cur     = seg->out;
      cur.par = mat->par;
      cur.cov = ROOT::Math::Similarity(mat->F, seg->out.cov) + mat->noise;
      res.F   = mat->F * seg->F * res.F;
    }
    auto const last = propagate(cur, z_target, particle, field, cfg);
    if (!last) {
      return std::nullopt;
    }
    res.out = last->out;
    res.F   = last->F * res.F;
    return res;
  }

} // namespace sand::tracker::kalman
