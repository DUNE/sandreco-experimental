// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "seed_fit_interface.hpp"

#include <kalman_engine/kalman_bridge/track_conversion.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>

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

    z_direction to_z_direction(int sign_of_pz) {
      if (sign_of_pz != +1 && sign_of_pz != -1) {
        UFW_EXCEPT(
            std::invalid_argument,
            fmt::format("sand::tracker::seeding: the direction of p_z of a seed must be +1 or -1, got {}", sign_of_pz));
      }
      return static_cast<z_direction>(sign_of_pz);
    }

  } // namespace

  state to_kalman_state(const sand::tracker::seed& s) {
    state out;
    out.z         = s.z;
    out.motion    = to_z_direction(s.z_direction);
    kalman::read_stored_state(s.state, s.covariance, out);
    return out;
  }

  void set_seed_state(sand::tracker::seed& s, const state& st) {
    s.z           = st.z;
    s.z_direction = sign(st.motion);
    kalman::write_stored_state(st, s.state, s.covariance);
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s,
                                   const std::vector<sand::tracker::kalman::located_hit>& hits,
                                   const sand::magnetic_field& field, double max_step) {
    constexpr char const* name = "sand::tracker::seeding::seed_quality";
    // ndf = hits - s_dim must be at least 1: the hits must outnumber the parameters x, y, tx, ty, q/p, t
    if (s.hits.size() < kalman::s_min_measurements) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the seed has {} hits, at least {} are needed (ndf >= 1)", name,
                                                    s.hits.size(), kalman::s_min_measurements));
    }
    if (hits.size() != s.hits.size()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: {} hits given for the {} keys of the seed", name, hits.size(), s.hits.size()));
    }
    std::vector<std::size_t> positions;
    positions.reserve(s.hits.size());
    for (std::size_t i = 0; i < s.hits.size(); ++i) {
      if (hits[i].hit != s.hits[i].get()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: hit {} given is the hit {} of the store, the key of the seed is {}", name, i,
                               hits[i].hit, s.hits[i].get()));
      }
      positions.push_back(s.hits[i].get());
    }
    std::sort(positions.begin(), positions.end());
    if (std::adjacent_find(positions.begin(), positions.end()) != positions.end()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the seed has a hit twice", name));
    }
    state const st = to_kalman_state(s);
    if (!std::isfinite(st.z)
        || std::any_of(s.state.begin(), s.state.end(), [](double x) { return !std::isfinite(x); })) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the state of the seed is not finite", name));
    }
    seed_quality_result q;
    // A failure that depends on the data: the reason, chi2 NaN and ndf 0
    auto const failure = [](std::string reason) {
      seed_quality_result f;
      f.reason = std::move(reason);
      f.chi2   = std::numeric_limits<double>::quiet_NaN();
      return f;
    };
    for (auto const& h : hits) {
      double const z   = h.wire->z();
      auto const there = kalman::propagate_to_plane_without_material(st, z, s_seed_time_particle, field, max_step);
      if (!there) {
        return failure(fmt::format("{}: the propagation of the seed from z = {} mm to the plane z = {} mm of the wire "
                                   "of hit {} failed",
                                   name, st.z, z, h.hit));
      }
      // The unsigned distance: the side is the one of the state
      int const side = kalman::wire_side(there->state, *h.wire);
      double const r = h.tdc - kalman::expected_tdc(there->state, *h.wire, side, h.calibration).value;
      if (!std::isfinite(r)) {
        return failure(fmt::format("{}: the residual of hit {} is not finite (TDC {} ns)", name, h.hit, h.tdc));
      }
      q.chi2 += r * r / (h.calibration.time_resolution * h.calibration.time_resolution);
    }
    q.ndf = static_cast<int>(s.hits.size()) - static_cast<int>(state::s_dim);
    return q;
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, const tracker_calibration& calibration,
                                   const sand::magnetic_field& field, double max_step) {
    std::vector<kalman::located_hit> located;
    located.reserve(s.hits.size());
    for (auto const& k : s.hits) {
      if (k.get() >= hits.size()) {
        UFW_EXCEPT(std::out_of_range, fmt::format("sand::tracker::seeding::seed_quality: hit key {} beyond the {} hits "
                                                  "of the store",
                                                  k.get(), hits.size()));
      }
      located.push_back(kalman::make_located_hit(k, hits, geo, calibration));
    }
    return seed_quality(s, located, field, max_step);
  }

} // namespace sand::tracker::seeding
