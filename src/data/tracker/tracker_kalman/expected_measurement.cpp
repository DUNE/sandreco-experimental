#include "expected_measurement.hpp"
#include "wire_axes.hpp"

#include <cmath>

namespace sand::tracker::kalman {

  expected_measurement expected_distance(const state& s, const geoinfo::tracker_info::wire& wire) {
    auto const axes = axes_of(wire);
    expected_measurement expected{};
    expected.value                 = axes.nx * (s.x() - wire.head.x()) + axes.ny * (s.y() - wire.head.y());
    expected.derivatives[state::X] = axes.nx;
    expected.derivatives[state::Y] = axes.ny;
    return expected;
  }

  namespace detail {

    void wire_distance(const state::vector_t& par, const geoinfo::tracker_info::wire& wire, double& d, double& L) {
      // Notation of the header and of docs/kalman/measurement_update.md: Delta = P0 - W0, v = (tx, ty, 1),
      // u = (ux, uy, 0)
      auto const [ux, uy, nx, ny] = axes_of(wire);
      double const dx = par[state::X] - wire.head.x(), dy = par[state::Y] - wire.head.y();
      double const tn = nx * par[state::TX] + ny * par[state::TY]; // t_n = n . (tx, ty), slope across the wire
      d               = (nx * dx + ny * dy) / std::sqrt(1. + tn * tn);

      double const vv = 1. + par[state::TX] * par[state::TX] + par[state::TY] * par[state::TY]; // v . v
      double const uv = ux * par[state::TX] + uy * par[state::TY];                              // u . v
      double const du = dx * ux + dy * uy;                                                      // Delta . u
      double const dv = dx * par[state::TX] + dy * par[state::TY];                              // Delta . v
      L               = (du - dv * uv / vv) / (1. - uv * uv / vv);
    }

  } // namespace detail

  expected_measurement expected_tdc(const state& s, const geoinfo::tracker_info::wire& wire, int side,
                                    const wire_calibration& calibration) {
    double d, L;
    detail::wire_distance(s.par, wire, d, L);
    expected_measurement expected{};
    expected.value = s.t() + L / calibration.wire_velocity + side * (d / calibration.drift_velocity) + calibration.t0;

    // Analytic derivatives of the side-fixed model. In the frame of the wire, with a = Delta . u, b = Delta . n,
    // t_u = u . (tx, ty), t_n = n . (tx, ty) and rho^2 = 1 + t_n^2 (see docs/kalman/measurement_update.md,
    // section "Projection matrix H"):
    //   d = b / rho,   L = a - b t_n t_u / rho^2
    // (the second is the formula of wire_distance, using v . v = 1 + t_u^2 + t_n^2). x and y enter through a and b,
    // tx and ty through t_u and t_n; q/p does not enter.
    auto const [ux, uy, nx, ny] = axes_of(wire);
    double const b              = nx * (s.x() - wire.head.x()) + ny * (s.y() - wire.head.y());
    double const tu             = ux * s.tx() + uy * s.ty();
    double const tn             = nx * s.tx() + ny * s.ty();
    double const rho2           = 1. + tn * tn;
    double const rho            = std::sqrt(rho2);

    double const dd_db  = 1. / rho;
    double const dd_dtn = -b * tn / (rho2 * rho);
    double const dL_da  = 1.;
    double const dL_db  = -tn * tu / rho2;
    double const dL_dtu = -b * tn / rho2;
    double const dL_dtn = -b * tu * (1. - tn * tn) / (rho2 * rho2);

    // d(t_TDC) with respect to a, b, t_u, t_n
    double const sv  = side * (1. / calibration.drift_velocity);
    double const iw  = 1. / calibration.wire_velocity;
    double const dta = iw * dL_da;
    double const dtb = iw * dL_db + sv * dd_db;
    double const dtu = iw * dL_dtu;
    double const dtn = iw * dL_dtn + sv * dd_dtn;

    expected.derivatives[state::X]   = ux * dta + nx * dtb;
    expected.derivatives[state::Y]   = uy * dta + ny * dtb;
    expected.derivatives[state::TX]  = ux * dtu + nx * dtn;
    expected.derivatives[state::TY]  = uy * dtu + ny * dtn;
    expected.derivatives[state::QOP] = 0.;
    expected.derivatives[state::T]   = 1.;
    return expected;
  }

  int wire_side(const state& s, const geoinfo::tracker_info::wire& wire) {
    double d, L;
    detail::wire_distance(s.par, wire, d, L);
    return d >= 0. ? +1 : -1;
  }

} // namespace sand::tracker::kalman
