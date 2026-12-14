// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include <kalman/track_conversion.hpp>

#include <kalman/hypothesis.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sand::tracker::kalman {

  namespace {

    using tracker_track = sand::tracker::track;

    // The state of sand::tracker::track (include/tracker/track.h, enum track::state_index) is a file format; the
    // Kalman state (kalman/state.hpp, s_dim and enum par) is internal to the library. They are defined apart on
    // purpose, and must describe the same parameters in the same order: checked here, the only place that sees both.

    /// The parameter of the Kalman state stored at each position of tracker::track::state
    struct state_parameter {
      tracker_track::state_index stored; ///< Position in tracker::track::state
      par kalman;                        ///< Position in the Kalman state vector
    };
    constexpr state_parameter s_state_layout[] = {
        {tracker_track::X, X},   {tracker_track::Y, Y},     {tracker_track::TX, TX},
        {tracker_track::TY, TY}, {tracker_track::QOP, QOP}, {tracker_track::T, T},
    };

    /// Whether a position of tracker::track::state and one of the Kalman state are the same position
    constexpr bool same_position(tracker_track::state_index stored, par kalman) {
      return static_cast<std::size_t>(stored) == static_cast<std::size_t>(kalman);
    }

#define SAND_LAYOUT_MESSAGE                                                                                            \
  " (include/tracker/track.h and src/data/tracker/kalman/state.hpp): the Kalman state layout changed: update "         \
  "tracker::track and its class version, see the comment of tracker::track::state_index in include/tracker/track.h"

    static_assert(tracker_track::state_size == s_dim,
                  "the size of the state of tracker::track is not the Kalman s_dim" SAND_LAYOUT_MESSAGE);
    static_assert(tracker_track::covariance_size == s_dim * (s_dim + 1) / 2,
                  "the size of the covariance of tracker::track is not s_dim (s_dim + 1) / 2" SAND_LAYOUT_MESSAGE);
    static_assert(std::size(s_state_layout) == s_dim,
                  "the table of the state parameters does not list every parameter" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::X, X),
                  "x is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::Y, Y),
                  "y is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::TX, TX),
                  "tx is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::TY, TY),
                  "ty is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::QOP, QOP),
                  "q/p is not at the same position in both states" SAND_LAYOUT_MESSAGE);
    static_assert(same_position(tracker_track::T, T),
                  "t is not at the same position in both states" SAND_LAYOUT_MESSAGE);

#undef SAND_LAYOUT_MESSAGE

    void check_z_direction(int z_direction) {
      if (z_direction != +1 && z_direction != -1) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman: the direction of p_z must be +1 or -1, got {}", z_direction));
      }
    }

    /// The code of the mass hypothesis as stored: its absolute value; zero is not a hypothesis
    int stored_hypothesis(int fit_hypothesis) {
      if (fit_hypothesis == 0) {
        UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman: the PDG code of the fit hypothesis must not be zero");
      }
      return std::abs(fit_hypothesis);
    }

    /// The stored code of a track must be positive
    void check_fit_hypothesis(const tracker_track& trk) {
      if (trk.fit_hypothesis <= 0) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::to_kalman_track: the fit hypothesis of the track is {}, it "
                               "must be a positive PDG code",
                               trk.fit_hypothesis));
      }
    }

    tracker_track::wire_side to_wire_side(int side) {
      if (side == +1) {
        return tracker_track::wire_side::left;
      }
      if (side == -1) {
        return tracker_track::wire_side::right;
      }
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman: a candidate has side {}, not +1 or -1", side));
    }

    int to_kalman_side(tracker_track::wire_side side) { return side == tracker_track::wire_side::left ? +1 : -1; }

    /// Position, in the order of the motion, of site k of a track whose sites are in the given order
    std::size_t motion_index(std::size_t k, std::size_t n, fit_direction order) {
      return order == fit_direction::along_motion ? k : n - 1 - k;
    }

    /// The sites and hits of trk in the order of the motion, without fit quantities
    tracker_track sites_only(const track& trk, int fit_hypothesis, int z_direction, fit_direction order,
                             const sand::tracker::tracker_hits& hits) {
      check_z_direction(z_direction);
      tracker_track out;
      out.fit_hypothesis = stored_hypothesis(fit_hypothesis);
      out.direction   = to_tracker_direction(order);
      out.z_direction = z_direction;
      auto const n    = trk.sites.size();
      out.sites.resize(n);
      for (std::size_t k = 0; k < n; ++k) {
        auto const& in = trk.sites[k];
        auto& s        = out.sites[motion_index(k, n, order)];
        s.z            = in.z;
        for (auto const& c : in.candidates) {
          tracker_track::hit_on_track h;
          h.hit  = hits.key(c.id);
          h.side = to_wire_side(c.side);
          s.hits.push_back(h);
        }
      }
      return out;
    }

    /// Summary of the fit of trk with the hypothesis code (already without sign): q/p on the first site along the
    /// motion, which is states.front() for a fit along the motion and states.back() against it
    tracker_track::hypothesis_fit summary(const track& trk, const daf_outcome& outcome, int code) {
      tracker_track::hypothesis_fit h;
      h.hypothesis = code;
      h.status     = to_tracker_status(outcome.status);
      if (!outcome.ok()) {
        h.reason = outcome.reason;
        return h;
      }
      auto const& fit = trk.fit;
      h.chi2          = fit.chi2;
      h.ndf           = fit.ndf;
      if (!fit.states.empty()) {
        auto const& first = fit.direction == fit_direction::along_motion ? fit.states.front() : fit.states.back();
        h.qop             = first.par[QOP];
        h.qop_sigma       = std::sqrt(first.cov(QOP, QOP));
      }
      return h;
    }

    /// Whether the sites of trk, taken in the given order with respect to the motion, have the z of the sites of t
    bool same_sites(const track& trk, const tracker_track& t, fit_direction order) {
      auto const n = trk.sites.size();
      for (std::size_t k = 0; k < n; ++k) {
        if (trk.sites[k].z != t.sites[motion_index(k, n, order)].z
            || trk.sites[k].candidates.size() != t.sites[motion_index(k, n, order)].hits.size()) {
          return false;
        }
      }
      return true;
    }

  } // namespace

  tracker_track::fit_direction to_tracker_direction(fit_direction dir) {
    return dir == fit_direction::against_motion ? tracker_track::fit_direction::against_motion
                                                : tracker_track::fit_direction::along_motion;
  }

  fit_direction to_kalman_direction(tracker_track::fit_direction dir) {
    return dir == tracker_track::fit_direction::against_motion ? fit_direction::against_motion
                                                               : fit_direction::along_motion;
  }

  tracker_track::fit_status to_tracker_status(daf_status status) {
    switch (status) {
    case daf_status::ok:
      return tracker_track::fit_status::ok;
    case daf_status::invalid_config:
      return tracker_track::fit_status::invalid_config;
    case daf_status::invalid_input:
      return tracker_track::fit_status::invalid_input;
    case daf_status::propagation_failed:
      return tracker_track::fit_status::propagation_failed;
    case daf_status::not_positive_definite:
      return tracker_track::fit_status::not_positive_definite;
    case daf_status::no_measurements:
      return tracker_track::fit_status::no_measurements;
    }
    UFW_EXCEPT(std::invalid_argument,
               fmt::format("sand::tracker::kalman::to_tracker_status: unknown status {}", static_cast<int>(status)));
  }

  tracker_track to_tracker_track(const track& trk, int fit_hypothesis, int z_direction, fit_direction order,
                                 const sand::tracker::tracker_hits& hits) {
    return sites_only(trk, fit_hypothesis, z_direction, order, hits);
  }

  tracker_track to_tracker_track(const track& trk, const daf_outcome& outcome, int fit_hypothesis, int z_direction,
                                 fit_direction dir, const sand::tracker::tracker_hits& hits,
                                 const reco_calibration& cal) {
    tracker_track out = sites_only(trk, fit_hypothesis, z_direction, dir, hits);
    out.status        = to_tracker_status(outcome.status);
    if (outcome.ok() && trk.fit.direction != dir) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::to_tracker_track: the fit result is in the other direction");
    }
    out.hypotheses.push_back(summary(trk, outcome, out.fit_hypothesis));
    if (!outcome.ok()) {
      out.reason = outcome.reason;
      return out;
    }

    auto const& fit = trk.fit;
    auto const n    = trk.sites.size();
    if (fit.states.size() != n || fit.weights.size() != n || fit.residuals.size() != n) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::to_tracker_track: the fit result does not have one entry per site");
    }
    out.chi2              = fit.chi2;
    out.ndf               = fit.ndf;
    double const variance = cal.time_resolution * cal.time_resolution;
    for (std::size_t k = 0; k < n; ++k) {
      auto const& in = trk.sites[k];
      auto const& st = fit.states[k];
      if (st.direction != z_direction) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::to_tracker_track: the direction of p_z of the fit is {}, not {}",
                               st.direction, z_direction));
      }
      if (fit.weights[k].size() != in.candidates.size() || fit.residuals[k].size() != in.candidates.size()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::to_tracker_track: the fit result of site {} does not have one "
                               "weight and residual per candidate",
                               k));
      }
      auto& s = out.sites[motion_index(k, n, dir)];
      for (auto const& a : s_state_layout) {
        s.state[a.stored] = st.par[a.kalman];
        for (auto const& b : s_state_layout) {
          s.set_cov(a.stored, b.stored, st.cov(a.kalman, b.kalman));
        }
      }
      for (std::size_t i = 0; i < in.candidates.size(); ++i) {
        auto const& c = in.candidates[i];
        auto& h       = s.hits[i];
        h.weight      = fit.weights[k][i];
        h.residual    = fit.residuals[k][i];
        double d, L;
        detail::wire_distance(st.par, c.wire, d, L);
        h.drift_radius  = cal.drift_distance(c.tdc - st.par[T] - L / cal.wire_velocity - cal.t0_offset);
        auto const p    = wire_time(st, c.wire, c.side, cal);
        double const rv = variance - ROOT::Math::Dot(p.H, st.cov * p.H);
        h.pull          = rv > 0. ? h.residual / std::sqrt(rv) : std::numeric_limits<double>::quiet_NaN();
      }
    }
    return out;
  }

  void add_hypothesis_fit(tracker_track& t, const track& trk, const daf_outcome& outcome, int fit_hypothesis) {
    auto const code = stored_hypothesis(fit_hypothesis);
    if (code == t.fit_hypothesis) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: {} is the fit hypothesis of the track, whose "
                             "fit is the one in the sites (to_tracker_track())",
                             code));
    }
    if (t.find_hypothesis(code) != nullptr) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: the track already has a summary of the "
                             "hypothesis {}",
                             code));
    }
    if (trk.sites.size() != t.sites.size()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: the fit has {} sites, the track {}",
                             trk.sites.size(), t.sites.size()));
    }
    // The same sites: in the order of the fit if it succeeded, in either order if it failed (no result to tell it)
    bool const same = outcome.ok() ? same_sites(trk, t, trk.fit.direction)
                                   : same_sites(trk, t, fit_direction::along_motion)
                                         || same_sites(trk, t, fit_direction::against_motion);
    if (!same) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::add_hypothesis_fit: the sites of the fit are not those of the track");
    }
    if (outcome.ok()) {
      if (trk.fit.states.size() != trk.sites.size()) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::add_hypothesis_fit: the fit result does not have one state per site");
      }
      auto const& first =
          trk.fit.direction == fit_direction::along_motion ? trk.fit.states.front() : trk.fit.states.back();
      if (first.direction != t.z_direction) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::add_hypothesis_fit: the direction of p_z of the fit is {}, "
                               "not {}",
                               first.direction, t.z_direction));
      }
    }
    t.hypotheses.push_back(summary(trk, outcome, code));
  }

  track to_kalman_track(const tracker_track& trk, const sand::tracker::tracker_hits& hits, const wire_lookup& wire_of,
                        const particle_hypothesis& hyp, refit_weights weights) {
    check_fit_hypothesis(trk);
    track out;
    out.hypothesis   = hyp;
    auto const order = to_kalman_direction(trk.direction);
    auto const n     = trk.sites.size();
    out.sites.resize(n);
    if (weights == refit_weights::stored) {
      out.initial_weights.resize(n);
    }
    for (std::size_t k = 0; k < n; ++k) {
      auto const& in = trk.sites[motion_index(k, n, order)];
      auto& s        = out.sites[k];
      s.z            = in.z;
      for (auto const& h : in.hits) {
        if (h.hit.get() >= hits.size()) {
          UFW_EXCEPT(std::out_of_range,
                     fmt::format("sand::tracker::kalman::to_kalman_track: key {} is not below the size {} of the store",
                                 h.hit.get(), hits.size()));
        }
        auto const& hit = hits[h.hit.get()];
        s.candidates.push_back({wire_of(hit), hit.tdc(), to_kalman_side(h.side), h.hit.get()});
        if (weights == refit_weights::stored) {
          if (std::isnan(h.weight)) {
            UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::to_kalman_track: the track has no weights (not "
                                              "fitted): refit it with the configured initial weights");
          }
          out.initial_weights[k].push_back(h.weight);
        }
      }
    }
    return out;
  }

  track to_kalman_track(const tracker_track& trk, const sand::tracker::tracker_hits& hits,
                        const sand::geoinfo::tracker_info& geo, const sand::particle_table& table,
                        refit_weights weights) {
    check_fit_hypothesis(trk);
    auto const wire_of = [&geo](const sand::tracker::hit& h) { return to_wire_geometry(geo.wire_at(h.channel())); };
    return to_kalman_track(trk, hits, wire_of, hypothesis_from_pdg(table, trk.fit_hypothesis), weights);
  }

  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w) {
    return wire_geometry({w.head.x(), w.head.y(), w.head.z()}, {w.tail.x(), w.tail.y(), w.tail.z()});
  }

  state to_kalman_state(const tracker_track& trk, std::size_t site) {
    if (!trk.fitted()) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::to_kalman_state: the track is not fitted");
    }
    if (site >= trk.sites.size()) {
      UFW_EXCEPT(std::out_of_range, fmt::format("sand::tracker::kalman::to_kalman_state: site {} beyond the {} sites",
                                                site, trk.sites.size()));
    }
    auto const& s = trk.sites[site];
    state out;
    out.z         = s.z;
    out.direction = trk.z_direction;
    for (auto const& a : s_state_layout) {
      out.par[a.kalman] = s.state[a.stored];
      for (auto const& b : s_state_layout) {
        out.cov(a.kalman, b.kalman) = s.cov(a.stored, b.stored);
      }
    }
    return out;
  }

  state to_kalman_state(const sand::tracker::seed& s) {
    check_z_direction(s.z_direction);
    state out;
    out.z         = s.z;
    out.direction = s.z_direction;
    for (auto const& a : s_state_layout) {
      out.par[a.kalman] = s.state[a.stored];
      for (auto const& b : s_state_layout) {
        out.cov(a.kalman, b.kalman) = s.cov(a.stored, b.stored);
      }
    }
    return out;
  }

  void set_seed_state(sand::tracker::seed& s, const state& st) {
    check_z_direction(st.direction);
    s.z           = st.z;
    s.z_direction = st.direction;
    for (auto const& a : s_state_layout) {
      s.state[a.stored] = st.par[a.kalman];
      for (auto const& b : s_state_layout) {
        s.set_cov(a.stored, b.stored, st.cov(a.kalman, b.kalman));
      }
    }
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const wire_lookup& wire_of, session& kf) {
    constexpr char const* name = "sand::tracker::kalman::seed_quality";
    // ndf = hits - s_dim must be at least 1: the hits must outnumber the parameters x, y, tx, ty, q/p, t
    if (s.hits.size() < s_dim + 1) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the seed has {} hits, at least {} are needed (ndf >= 1)", name,
                                                    s.hits.size(), s_dim + 1));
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
    state const st = to_kalman_state(s);
    if (!std::isfinite(st.z)
        || std::any_of(s.state.begin(), s.state.end(), [](double x) { return !std::isfinite(x); })) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: the state of the seed is not finite", name));
    }
    auto const& cal       = kf.calibration();
    double const variance = cal.time_resolution * cal.time_resolution; // the measurement variance of the DAF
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
      auto const& h         = hits[k.get()];
      wire_geometry const w = wire_of(h);
      auto const p          = kf.propagate_in_field(st, w.z(), s_seed_time_hypothesis);
      if (!p) {
        return failure(seed_quality_status::propagation_failed,
                       fmt::format("{}: the propagation of the seed from z = {} mm to the plane z = {} mm of the wire "
                                   "of hit {} failed",
                                   name, st.z, w.z(), k.get()));
      }
      // The unsigned distance: the side is the sign of the distance of closest approach of the state
      double d, L;
      detail::wire_distance(p->out.par, w, d, L);
      int const side = d >= 0. ? +1 : -1;
      double const r = h.tdc() - wire_time(p->out, w, side, cal).value;
      if (!std::isfinite(r)) {
        return failure(seed_quality_status::residual_not_finite,
                       fmt::format("{}: the residual of hit {} is not finite (TDC {} ns)", name, k.get(), h.tdc()));
      }
      q.chi2 += r * r / variance;
    }
    q.ndf = static_cast<int>(s.hits.size()) - static_cast<int>(s_dim);
    return q;
  }

  seed_quality_result seed_quality(const sand::tracker::seed& s, const sand::tracker::tracker_hits& hits,
                                   const sand::geoinfo::tracker_info& geo, session& kf) {
    auto const wire_of = [&geo](const sand::tracker::hit& h) { return to_wire_geometry(geo.wire_at(h.channel())); };
    return seed_quality(s, hits, wire_of, kf);
  }

} // namespace sand::tracker::kalman
