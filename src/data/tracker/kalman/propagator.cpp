#include <kalman/propagator.hpp>

#include <Geant4/CLHEP/Units/PhysicalConstants.h>
#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  namespace {
    /// p [MeV] = kappa * B [T] * R [mm] for a unit charge: the field is a number in tesla, see state.hpp
    constexpr double kappa = CLHEP::c_light * CLHEP::tesla;

    /// Field [T] at the global position (x, y, z) [mm], read through the probe
    detail::field_vector field_at(sand::field_probe& probe, double x, double y, double z) {
      sand::dir_3d const b = probe.field_at(sand::pos_3d(x, y, z));
      return {b.X(), b.Y(), b.Z()};
    }

    /// |q| divides the mass in the time of flight; written with ! so that NaN is rejected too
    void check_hypothesis(const particle_hypothesis& hyp) {
      if (!(hyp.abs_charge > 0.) || !(hyp.mass >= 0.)) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::propagate: the particle hypothesis needs abs_charge > 0 and "
                   "mass >= 0");
      }
    }
  } // namespace

  namespace detail {

    void derivatives(const vector_t& s, int sigma, const particle_hypothesis& hyp, const field_vector& b, vector_t& f,
                     matrix_t& A) {
      double const tx = s[TX], ty = s[TY], q = s[QOP];
      double const nv = std::sqrt(1. + tx * tx + ty * ty); // |v|, v = (tx, ty, 1)
      double const ax = tx * ty * b[0] - (1. + tx * tx) * b[1] + ty * b[2];
      double const ay = (1. + ty * ty) * b[0] - tx * ty * b[1] - tx * b[2];
      double const mq = hyp.mass / hyp.abs_charge;       // m/|q|: 1/beta = sqrt(1 + m^2/p^2), p = |q|/|q/p|
      double const g  = std::sqrt(1. + mq * mq * q * q); // 1/beta
      double const kq = sigma * kappa * q;

      f[X]   = tx;
      f[Y]   = ty;
      f[TX]  = kq * nv * ax;
      f[TY]  = kq * nv * ay;
      f[QOP] = 0.;
      f[T]   = sigma * nv * g / CLHEP::c_light; // q/p = 0 gives 1/beta = 1: no dependence on the hypothesis

      double const dax_dtx = ty * b[0] - 2. * tx * b[1];
      double const dax_dty = tx * b[0] + b[2];
      double const day_dtx = -ty * b[1] - b[2];
      double const day_dty = 2. * ty * b[0] - tx * b[1];

      A          = matrix_t();
      A(X, TX)   = 1.;
      A(Y, TY)   = 1.;
      A(TX, TX)  = kq * (tx / nv * ax + nv * dax_dtx);
      A(TX, TY)  = kq * (ty / nv * ax + nv * dax_dty);
      A(TX, QOP) = sigma * kappa * nv * ax;
      A(TY, TX)  = kq * (tx / nv * ay + nv * day_dtx);
      A(TY, TY)  = kq * (ty / nv * ay + nv * day_dty);
      A(TY, QOP) = sigma * kappa * nv * ay;
      A(T, TX)   = sigma * tx / nv * g / CLHEP::c_light;
      A(T, TY)   = sigma * ty / nv * g / CLHEP::c_light;
      A(T, QOP)  = sigma * nv * (mq * mq * q / g) / CLHEP::c_light;
    }

  } // namespace detail

  std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                              sand::field_probe& probe, const propagator_config& cfg) {
    // The settings have no defaults: a value-initialised config (zeros) would divide by zero below
    if (!(cfg.max_step > 0.) || !(cfg.max_slope > 0.)) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::propagate: max_step and max_slope must be positive (set them "
                 "from the configuration)");
    }
    check_hypothesis(hyp);
    propagation_result res;
    res.F           = ROOT::Math::SMatrixIdentity();
    vector_t s      = in.par;
    double z        = in.z;
    double const L  = z_target - z;
    int const nst   = std::max(1, static_cast<int>(std::ceil(std::abs(L) / cfg.max_step)));
    double const h  = L / nst;
    int const sigma = in.direction; // sign of p_z

    // Stage i (notation of docs/kalman/propagation.md): the field b_i is read at the position of the stage state,
    // f_i (phi_i in that page) and A_i are evaluated there, and J_i is the matching stage of the Jacobian. Reading the
    // field at every stage makes the scheme a true RK4 in a non-uniform field too; the field gradients are still
    // neglected in A_i.
    vector_t f1, f2, f3, f4;
    matrix_t A1, A2, A3, A4;
    for (int i = 0; i < nst; ++i) {
      auto const b1 = field_at(probe, s[X], s[Y], z);
      detail::derivatives(s, sigma, hyp, b1, f1, A1);
      matrix_t const J1 = A1 * res.F;

      vector_t const s2 = s + 0.5 * h * f1;
      auto const b2     = field_at(probe, s2[X], s2[Y], z + 0.5 * h);
      detail::derivatives(s2, sigma, hyp, b2, f2, A2);
      matrix_t const J2 = A2 * (res.F + 0.5 * h * J1);

      vector_t const s3 = s + 0.5 * h * f2;
      auto const b3     = field_at(probe, s3[X], s3[Y], z + 0.5 * h);
      detail::derivatives(s3, sigma, hyp, b3, f3, A3);
      matrix_t const J3 = A3 * (res.F + 0.5 * h * J2);

      vector_t const s4 = s + h * f3;
      auto const b4     = field_at(probe, s4[X], s4[Y], z + h);
      detail::derivatives(s4, sigma, hyp, b4, f4, A4);
      matrix_t const J4 = A4 * (res.F + h * J3);

      double const nv0 = std::sqrt(1. + s[TX] * s[TX] + s[TY] * s[TY]);
      s += h / 6. * (f1 + 2. * f2 + 2. * f3 + f4);
      res.F += h / 6. * (J1 + 2. * J2 + 2. * J3 + J4);
      double const nv1 = std::sqrt(1. + s[TX] * s[TX] + s[TY] * s[TY]);
      res.path_length += 0.5 * (nv0 + nv1) * std::abs(h);
      z += h;

      if (std::abs(s[TX]) > cfg.max_slope || std::abs(s[TY]) > cfg.max_slope) {
        return std::nullopt;
      }
    }

    res.out.z         = z_target;
    res.out.par       = s;
    res.out.direction = sigma;
    res.out.cov       = ROOT::Math::Similarity(res.F, in.cov);
    return res;
  }

  std::optional<propagation_result> propagate(const state& in, double z_target, const particle_hypothesis& hyp,
                                              sand::field_probe& probe, sand::material_probe& material,
                                              const scattering_context& ms, const propagator_config& cfg) {
    // Before any computation, whether layers are crossed or not: the result must not depend on the material found
    check_hypothesis(hyp);
    check_energy_loss_hypothesis(hyp, "sand::tracker::kalman::propagate");
    check_scattering_context(ms, "sand::tracker::kalman::propagate");
    auto const layers = material.crossed_layers(sand::pos_3d(in.par[X], in.par[Y], in.z), in.par[TX], in.par[TY],
                                                in.direction, z_target);
    if (layers.empty()) {
      return propagate(in, z_target, hyp, probe, cfg);
    }
    int const loss_sign = energy_loss_sign(in.direction, in.z, z_target);

    propagation_result res;
    res.F     = ROOT::Math::SMatrixIdentity();
    state cur = in;
    for (auto const& l : layers) {
      auto const seg = propagate(cur, l.z, hyp, probe, cfg);
      if (!seg) {
        return std::nullopt;
      }
      auto const mat = material_step(seg->out.par, l, hyp, loss_sign, ms);
      if (!mat) {
        return std::nullopt;
      }
      cur     = seg->out;
      cur.par = mat->par;
      cur.cov = ROOT::Math::Similarity(mat->F, seg->out.cov) + mat->noise;
      res.F   = mat->F * seg->F * res.F;
      res.path_length += seg->path_length;
    }
    auto const last = propagate(cur, z_target, hyp, probe, cfg);
    if (!last) {
      return std::nullopt;
    }
    res.out = last->out;
    res.F   = last->F * res.F;
    res.path_length += last->path_length;
    return res;
  }

  double track_thickness(const state& in, double z_target, const particle_hypothesis& hyp, sand::field_probe& probe,
                         sand::material_probe& material, const propagator_config& cfg) {
    check_hypothesis(hyp);
    check_energy_loss_hypothesis(hyp, "sand::tracker::kalman::track_thickness");
    auto const layers   = material.crossed_layers(sand::pos_3d(in.par[X], in.par[Y], in.z), in.par[TX], in.par[TY],
                                                  in.direction, z_target);
    int const loss_sign = energy_loss_sign(in.direction, in.z, z_target);
    // The parameters of the material step do not depend on the thickness of the track: any valid value follows the
    // same trajectory, and the noise is not used
    scattering_context const any{0.};
    state cur      = in;
    bool following = true; // whether cur is still on the trajectory
    double total   = 0.;
    for (auto const& l : layers) {
      if (following) {
        auto const seg = propagate(cur, l.z, hyp, probe, cfg);
        following      = static_cast<bool>(seg);
        if (seg) {
          cur = seg->out;
        }
      }
      total += layer_path_length(l, cur.par[TX], cur.par[TY]) / l.material.radiation_length;
      if (following) {
        auto const mat = material_step(cur.par, l, hyp, loss_sign, any);
        following      = static_cast<bool>(mat);
        if (mat) {
          cur.par = mat->par;
        }
      }
    }
    return total;
  }

} // namespace sand::tracker::kalman
