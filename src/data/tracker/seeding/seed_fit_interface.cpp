// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "seed_fit_interface.hpp"

#include <kalman_bridge/kalman_wire.hpp>
#include <kalman_bridge/track_conversion.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sand::tracker::seeding {

  namespace {

    void check_z_direction(int z_direction) {
      if (z_direction != +1 && z_direction != -1) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::seeding: the direction of p_z of a seed must be +1 or -1, got {}",
                               z_direction));
      }
    }

  } // namespace

  kalman::state to_kalman_state(const sand::tracker::seed& s) {
    check_z_direction(s.z_direction);
    kalman::state out;
    out.z         = s.z;
    out.direction = s.z_direction;
    kalman::read_stored_state(s.state, s.covariance, out);
    return out;
  }

  void set_seed_state(sand::tracker::seed& s, const kalman::state& st) {
    check_z_direction(st.direction);
    s.z           = st.z;
    s.z_direction = st.direction;
    kalman::write_stored_state(st, s.state, s.covariance);
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const wire_lookup& wire_of, kalman::session& kf) {
    constexpr char const* name = "sand::tracker::seeding::seed_quality";
    // ndf = hits - s_dim must be at least 1: the hits must outnumber the parameters x, y, tx, ty, q/p, t
    if (s.hits.size() < kalman::s_min_measurements) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the seed has {} hits, at least {} are needed (ndf >= 1)", name,
                                                    s.hits.size(), kalman::s_min_measurements));
    }
    std::vector<std::size_t> positions;
    positions.reserve(s.hits.size());
    for (auto const& k : s.hits) {
      if (k.get() >= hits.size()) {
        UFW_EXCEPT(std::out_of_range,
                   fmt::format("{}: hit key {} beyond the {} hits of the store", name, k.get(), hits.size()));
      }
      positions.push_back(k.get());
    }
    std::sort(positions.begin(), positions.end());
    if (std::adjacent_find(positions.begin(), positions.end()) != positions.end()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the seed has a hit twice", name));
    }
    kalman::state const st = to_kalman_state(s);
    if (!std::isfinite(st.z)
        || std::any_of(s.state.begin(), s.state.end(), [](double x) { return !std::isfinite(x); })) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the state of the seed is not finite", name));
    }
    auto const& cal       = kf.calibration();
    double const variance = cal.time_variance();
    seed_quality_result q;
    // A failure that depends on the data: the status and the reason, chi2 NaN and ndf 0
    auto const failure = [](seed_quality_status status, std::string reason) {
      seed_quality_result f;
      f.status = status;
      f.reason = std::move(reason);
      f.chi2   = std::numeric_limits<double>::quiet_NaN();
      return f;
    };
    for (auto const& k : s.hits) {
      auto const& h                 = hits[k.get()];
      kalman::wire_geometry const w = wire_of(h);
      auto const p                  = kf.propagate_in_field(st, w.z(), s_seed_time_hypothesis);
      if (!p) {
        return failure(seed_quality_status::propagation_failed,
                       fmt::format("{}: the propagation of the seed from z = {} mm to the plane z = {} mm of the wire "
                                   "of hit {} failed",
                                   name, st.z, w.z(), k.get()));
      }
      // The unsigned distance: the side is the one of the state
      double const r = h.tdc() - kalman::wire_time(p->out, w, kalman::wire_side(p->out, w), cal).value;
      if (!std::isfinite(r)) {
        return failure(seed_quality_status::residual_not_finite,
                       fmt::format("{}: the residual of hit {} is not finite (TDC {} ns)", name, k.get(), h.tdc()));
      }
      q.chi2 += r * r / variance;
    }
    q.ndf = static_cast<int>(s.hits.size()) - static_cast<int>(kalman::s_dim);
    return q;
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, kalman::session& kf) {
    auto const wire_of = [&geo](const sand::tracker::wire_hit& h) {
      return kalman::to_wire_geometry(geo.wire_at(h.channel()));
    };
    return seed_quality(s, hits, wire_of, kf);
  }

} // namespace sand::tracker::seeding
