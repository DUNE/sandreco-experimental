#include "expected_measurement.hpp"

#include <cmath>

namespace sand::tracker::kalman {

  wire_geometry::wire_geometry(const sand::pos_3d& head, const sand::pos_3d& tail) : m_head(head), m_tail(tail) {
    sand::dir_3d const d = tail - head;
    m_length             = d.Rho();
    // Divided component by component: dir_3d / a multiplies by 1 / a, which rounds differently
    m_ux = d.x() / m_length;
    m_uy = d.y() / m_length;
  }

  prediction wire_position(const state& s, const wire_geometry& w) {
    double nx, ny;
    w.normal(nx, ny);
    prediction p;
    p.value = nx * (s.x() - w.head().x()) + ny * (s.y() - w.head().y());
    p.H[state::X] = nx;
    p.H[state::Y] = ny;
    return p;
  }

  namespace detail {

    void wire_distance(const state::vector_t& par, const wire_geometry& w, double& d, double& L) {
      // Notation of the header and of docs/kalman/measurement_update.md: Delta = P0 - W0, v = (tx, ty, 1),
      // u = (ux, uy, 0)
      double ux, uy, nx, ny;
      w.along(ux, uy);
      w.normal(nx, ny);
      double const dx = par[state::X] - w.head().x(), dy = par[state::Y] - w.head().y();
      double const tn = nx * par[state::TX] + ny * par[state::TY]; // t_n = n . (tx, ty), slope across the wire
      d               = (nx * dx + ny * dy) / std::sqrt(1. + tn * tn);

      double const vv = 1. + par[state::TX] * par[state::TX] + par[state::TY] * par[state::TY]; // v . v
      double const uv = ux * par[state::TX] + uy * par[state::TY];                              // u . v
      double const du = dx * ux + dy * uy;                          // Delta . u
      double const dv = dx * par[state::TX] + dy * par[state::TY];  // Delta . v
      L               = (du - dv * uv / vv) / (1. - uv * uv / vv);
    }

  } // namespace detail

  prediction wire_time(const state& s, const wire_geometry& w, int side, const wire_calibration& calibration) {
    double d, L;
    detail::wire_distance(s.par, w, d, L);
    prediction p;
    p.value = s.t() + L / calibration.wire_velocity + side * (d / calibration.drift_velocity) + calibration.t0;

    // Analytic derivatives of the side-fixed model. In the frame of the wire, with a = Delta . u, b = Delta . n,
    // t_u = u . (tx, ty), t_n = n . (tx, ty) and rho^2 = 1 + t_n^2 (see docs/kalman/measurement_update.md,
    // section "Projection matrix H"):
    //   d = b / rho,   L = a - b t_n t_u / rho^2
    // (the second is the formula of wire_distance, using v . v = 1 + t_u^2 + t_n^2). x and y enter through a and b,
    // tx and ty through t_u and t_n; q/p does not enter.
    double ux, uy, nx, ny;
    w.along(ux, uy);
    w.normal(nx, ny);
    double const b    = nx * (s.x() - w.head().x()) + ny * (s.y() - w.head().y());
    double const tu   = ux * s.tx() + uy * s.ty();
    double const tn   = nx * s.tx() + ny * s.ty();
    double const rho2 = 1. + tn * tn;
    double const rho  = std::sqrt(rho2);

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

    p.H[state::X]   = ux * dta + nx * dtb;
    p.H[state::Y]   = uy * dta + ny * dtb;
    p.H[state::TX]  = ux * dtu + nx * dtn;
    p.H[state::TY]  = uy * dtu + ny * dtn;
    p.H[state::QOP] = 0.;
    p.H[state::T]   = 1.;
    return p;
  }

  int wire_side(const state& s, const wire_geometry& w) {
    double d, L;
    detail::wire_distance(s.par, w, d, L);
    return d >= 0. ? +1 : -1;
  }

  double drift_radius(const state& s, const wire_geometry& w, double tdc, const wire_calibration& calibration) {
    double d, L;
    detail::wire_distance(s.par, w, d, L);
    return (tdc - s.t() - L / calibration.wire_velocity - calibration.t0) * calibration.drift_velocity;
  }

} // namespace sand::tracker::kalman
