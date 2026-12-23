#include "bending_frame.hpp"

#include <ufw/utils.hpp>

#include <cmath>
#include <stdexcept>

namespace sand::tracker::seeding {

  bending_frame make_bending_frame(const sand::dir_3d& field, double min_sin) {
    double const mag = field.R();
    if (!(mag > 0.) || !std::isfinite(mag)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::seeding::make_bending_frame: the field ({}, {}, {}) T has no direction",
                             field.x(), field.y(), field.z()));
    }
    bending_frame f;
    f.field = mag;
    // The unit vectors divided component by component: dir_3d / a multiplies by 1 / a, which rounds differently
    f.b              = sand::dir_3d(field.x() / mag, field.y() / mag, field.z() / mag);
    double const sin = std::hypot(f.b.x(), f.b.y());
    if (!(sin >= min_sin)) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::seeding::make_bending_frame: the field ({}, {}, {}) T is too close to z "
                             "(sine of the angle {}, at least {} needed): the stations do not measure its curvature",
                             field.x(), field.y(), field.z(), sin, min_sin));
    }
    sand::dir_3d const w(-f.b.z() * f.b.x(), -f.b.z() * f.b.y(), 1. - f.b.z() * f.b.z());
    double const wn = w.R();
    f.w             = sand::dir_3d(w.x() / wn, w.y() / wn, w.z() / wn);
    f.v             = f.b.Cross(f.w);
    return f;
  }

} // namespace sand::tracker::seeding
