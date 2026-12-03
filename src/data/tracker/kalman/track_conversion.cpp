// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include <kalman/track_conversion.hpp>

#include <kalman/hypothesis.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace sand::tracker::kalman {

  namespace {

    using tracker_track = sand::tracker::track;

    void check_z_direction(int z_direction) {
      if (z_direction != +1 && z_direction != -1) {
        throw std::invalid_argument("sand::tracker::kalman: the direction of p_z must be +1 or -1, got "
                                    + std::to_string(z_direction));
      }
    }

    tracker_track::wire_side to_wire_side(int side) {
      if (side == +1) {
        return tracker_track::wire_side::left;
      }
      if (side == -1) {
        return tracker_track::wire_side::right;
      }
      throw std::invalid_argument("sand::tracker::kalman: a candidate has side " + std::to_string(side)
                                  + ", not +1 or -1");
    }

    int to_kalman_side(tracker_track::wire_side side) { return side == tracker_track::wire_side::left ? +1 : -1; }

    /// Position, in the order of the motion, of site k of a track whose sites are in the given order
    std::size_t motion_index(std::size_t k, std::size_t n, fit_direction order) {
      return order == fit_direction::along_motion ? k : n - 1 - k;
    }

    /// The sites and hits of trk in the order of the motion, without fit quantities
    tracker_track sites_only(const track& trk, int pdg, int z_direction, fit_direction order,
                             const sand::tracker::tracker_hits& hits) {
      check_z_direction(z_direction);
      tracker_track out;
      out.pdg         = pdg;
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
    throw std::invalid_argument("sand::tracker::kalman::to_tracker_status: unknown status "
                                + std::to_string(static_cast<int>(status)));
  }

  tracker_track to_tracker_track(const track& trk, int pdg, int z_direction, fit_direction order,
                                 const sand::tracker::tracker_hits& hits) {
    return sites_only(trk, pdg, z_direction, order, hits);
  }

  tracker_track to_tracker_track(const track& trk, const daf_outcome& outcome, int pdg, int z_direction,
                                 fit_direction dir, const sand::tracker::tracker_hits& hits,
                                 const reco_calibration& cal) {
    tracker_track out = sites_only(trk, pdg, z_direction, dir, hits);
    out.status        = to_tracker_status(outcome.status);
    if (!outcome.ok()) {
      out.reason = outcome.reason;
      return out;
    }

    auto const& fit = trk.fit;
    auto const n    = trk.sites.size();
    if (fit.direction != dir) {
      throw std::invalid_argument("sand::tracker::kalman::to_tracker_track: the fit result is in the other direction");
    }
    if (fit.states.size() != n || fit.weights.size() != n || fit.residuals.size() != n) {
      throw std::invalid_argument(
          "sand::tracker::kalman::to_tracker_track: the fit result does not have one entry per site");
    }
    out.chi2              = fit.chi2;
    out.ndf               = fit.ndf;
    double const variance = cal.time_resolution * cal.time_resolution;
    for (std::size_t k = 0; k < n; ++k) {
      auto const& in = trk.sites[k];
      auto const& st = fit.states[k];
      if (st.direction != z_direction) {
        throw std::invalid_argument("sand::tracker::kalman::to_tracker_track: the direction of p_z of the fit is "
                                    + std::to_string(st.direction) + ", not " + std::to_string(z_direction));
      }
      if (fit.weights[k].size() != in.candidates.size() || fit.residuals[k].size() != in.candidates.size()) {
        throw std::invalid_argument("sand::tracker::kalman::to_tracker_track: the fit result of site "
                                    + std::to_string(k) + " does not have one weight and residual per candidate");
      }
      auto& s = out.sites[motion_index(k, n, dir)];
      for (std::size_t i = 0; i < tracker_track::state_size; ++i) {
        s.state[i] = st.par[i];
        for (std::size_t j = 0; j <= i; ++j) {
          s.set_cov(i, j, st.cov(i, j));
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

  track to_kalman_track(const tracker_track& trk, const sand::tracker::tracker_hits& hits, const wire_lookup& wire_of,
                        const particle_hypothesis& hyp, refit_weights weights) {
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
        auto const& hit = hits.at(h.hit.get());
        s.candidates.push_back({wire_of(hit), hit.tdc(), to_kalman_side(h.side), h.hit.get()});
        if (weights == refit_weights::stored) {
          if (std::isnan(h.weight)) {
            throw std::invalid_argument("sand::tracker::kalman::to_kalman_track: the track has no weights (not "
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
    auto const wire_of = [&geo](const sand::tracker::hit& h) { return to_wire_geometry(geo.wire_at(h.channel())); };
    return to_kalman_track(trk, hits, wire_of, hypothesis_from_pdg(table, trk.pdg), weights);
  }

  wire_geometry to_wire_geometry(const sand::geoinfo::tracker_info::wire& w) {
    return wire_geometry({w.head.x(), w.head.y(), w.head.z()}, {w.tail.x(), w.tail.y(), w.tail.z()});
  }

  state to_kalman_state(const tracker_track& trk, std::size_t site) {
    if (!trk.fitted()) {
      throw std::invalid_argument("sand::tracker::kalman::to_kalman_state: the track is not fitted");
    }
    auto const& s = trk.sites.at(site);
    state out;
    out.z         = s.z;
    out.direction = trk.z_direction;
    for (std::size_t i = 0; i < tracker_track::state_size; ++i) {
      out.par[i] = s.state[i];
      for (std::size_t j = 0; j <= i; ++j) {
        out.cov(i, j) = s.cov(i, j);
      }
    }
    return out;
  }

} // namespace sand::tracker::kalman
