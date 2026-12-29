#include "road_daf.hpp"

#include <tracker_kalman/expected_measurement.hpp>
#include <tracker_kalman/propagation.hpp>
#include <tracker_kalman/wire_axes.hpp>
#include <seeding/seed_fit_interface.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <utility>

namespace sand::tracker::finding {

  namespace kf = sand::tracker::kalman;
  namespace su = sand::utils;

  std::optional<std::string> check(const road_config& cfg) {
    if (auto p = su::first({su::number("road_sigmas", cfg.sigmas, 0., false),
                            su::number("road_time_tolerance", cfg.time_tolerance, 0., true),
                            su::integer("max_missing_stations", cfg.max_missing_stations, 0),
                            su::integer("road_passes", cfg.passes, 1),
                            su::integer("road_first_stations", cfg.first_stations, 0)})) {
      return p;
    }
    // A limited first road needs a second one to reach the whole tracker
    if (cfg.first_stations > 0 && cfg.passes < 2) {
      return fmt::format("'road_first_stations' {} limits the first road, 'road_passes' must then be at least 2 (or "
                         "'road_first_stations' 0), got {}.",
                         cfg.first_stations, cfg.passes);
    }
    return std::nullopt;
  }

  namespace {

    // Whether a time is compatible with a closed interval [earliest, latest]: earliest - tolerance <= t <=
    // latest + tolerance, false for a NaN time. The time gate of the road: a predicted crossing time against the
    // crossing-time interval of a hit (sand::tracker::wire_hit::crossing_interval(), the times at which a particle can
    // cross the plane of the wire given the TDC), whose ends are both possible times; the tolerance is >= 0.
    bool in_closed_interval(double t, double earliest, double latest, double tolerance) {
      return t >= earliest - tolerance && t <= latest + tolerance;
    }

    /// The state moved to the plane z outside a fit: the radiation lengths of the scattering formula are those of the
    /// stretch, along the straight line of the state
    std::optional<kf::propagation> propagate_to(const state& in, double z, const sand::particle& particle,
                                                const kf::propagation_setup& setup) {
      double const radiation_lengths = setup.material.radiation_lengths(in.position(), in.direction(), z);
      return kf::propagate_to_plane(in, z, particle, radiation_lengths, setup);
    }

    /// Why a direction of the road stopped
    enum class road_stop {
      tracker_end,        ///< No more planes
      missing_stations,   ///< More than max_missing_stations consecutive stations without a gated hit
      propagation_failed, ///< The propagation failed: track too steep, or stopped in the material
      station_limit,      ///< The walk reached its limit of stations (the first road of road_daf())
    };

    /// A road: the sites with gated hits, and why each direction stopped
    struct road {
      std::vector<sand::tracker::kalman::site> sites; ///< Sites with candidates, increasing z
      road_stop downstream{road_stop::tracker_end};   ///< Why the walk towards larger z stopped
      road_stop upstream{road_stop::tracker_end};     ///< Why the walk towards smaller z stopped
    };

    /**
     * @brief Distance gate: whether a wire is close enough to the predicted crossing of its plane.
     *
     * With c the signed distance of the crossing point from the wire in the wire plane and H its derivatives
     * (kalman::expected_distance()), the wire passes if
     *
     *     |c| <= rho max_radius + sigmas sqrt(H C H^T)
     *
     * with C the covariance of the state and rho = sqrt(1 + t_n^2), t_n the slope of the track across the wire
     * (n . (tx, ty), n the normal of kalman::wire_axes): a drift radius r, the distance of closest
     * approach in space, is the distance rho r in the wire plane (kalman::detail::wire_distance()). For a track
     * orthogonal to the planes rho = 1 and the gate is max_radius + sigmas times the error of the position across the
     * wire.
     *
     * @param s      State on the plane of the wire
     * @param wire   The wire
     * @param sigmas Width of the gate in standard deviations
     */
    bool in_distance_gate(const state& s, const sand::geoinfo::tracker_info::wire& wire, double sigmas) {
      auto const distance   = kf::expected_distance(s, wire);
      auto const axes       = kf::axes_of(wire);
      double const tn       = axes.nx * s.tx() + axes.ny * s.ty();
      double const rho      = std::sqrt(1. + tn * tn);
      double const variance = ROOT::Math::Similarity(distance.derivatives, s.cov);
      double const sigma    = variance > 0. ? std::sqrt(variance) : 0.;
      return std::abs(distance.value) <= rho * wire.max_radius + sigmas * sigma;
    }

    /// The hits of the window that the road may use, by plane
    std::vector<std::vector<std::size_t>> hits_by_plane(const window_hits& hits, const std::vector<bool>& available,
                                                        std::size_t planes) {
      std::vector<std::vector<std::size_t>> by(planes);
      for (std::size_t k = 0; k < hits.hits.size(); ++k) {
        if (!available[k]) {
          continue;
        }
        auto const plane = hits.hits[k].place.plane_along_z;
        if (plane >= planes) {
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("sand::tracker::finding::build_road: the hit {} is on plane {}, there are {} planes.",
                                 hits.hits[k].hit, plane, planes));
        }
        by[plane].push_back(k);
      }
      return by;
    }

    /**
     * One direction of the walk. order: the planes to visit, in order; anchors: those ahead of the start, in the order
     * of the walk (the walk takes each one when it reaches its z). Returns why it stopped and appends the sites.
     */
    road_stop walk(const state& start, const std::vector<std::size_t>& order, const std::vector<state>& ahead,
                   int sense, const plane_list& planes, const window_hits& hits,
                   const std::vector<std::vector<std::size_t>>& by_plane, const kf::propagation_setup& setup,
                   const sand::particle& particle, const road_config& cfg, int max_stations,
                   std::vector<kf::site>& sites) {
      std::optional<state> current     = start;
      std::size_t next_anchor          = 0;
      int missing                      = 0;
      bool station_has_hit             = false;
      std::optional<std::size_t> station;
      int walked = 0;
      // Whether the walk reached z (sense +1: z increasing)
      auto const reached = [&](double z_anchor, double z_plane) { return sense * (z_plane - z_anchor) >= 0.; };
      for (auto p : order) {
        auto const& pl = *planes[p];
        while (next_anchor < ahead.size() && reached(ahead[next_anchor].z, pl.z)) {
          current = ahead[next_anchor++];
          missing = 0;
        }
        bool const anchor_ahead = next_anchor < ahead.size();
        if (!station || pl.station_index != *station) {
          // Consecutive stations: a station with a gated hit starts the count again
          if (station && station_has_hit) {
            missing = 0;
          } else if (station) {
            ++missing;
            if (missing > cfg.max_missing_stations && !anchor_ahead) {
              return road_stop::missing_stations;
            }
          }
          station         = pl.station_index;
          station_has_hit = false;
          if (max_stations > 0 && ++walked > max_stations) {
            return road_stop::station_limit;
          }
        }
        auto const& on_plane = by_plane[p];
        if (on_plane.empty() || !current) {
          continue;
        }
        auto const propagated = propagate_to(*current, pl.z, particle, setup);
        if (!propagated) {
          if (!anchor_ahead) {
            return road_stop::propagation_failed;
          }
          current.reset(); // resumes at the next anchor
          continue;
        }
        current = propagated->state;
        kf::site site{pl.z, {}};
        for (auto k : on_plane) {
          auto const& h = hits.hits[k];
          if (in_closed_interval(current->t(), h.crossing_interval.earliest(), h.crossing_interval.latest(),
                                 cfg.time_tolerance)
              && in_distance_gate(*current, *h.wire, cfg.sigmas)) {
            site.candidates.push_back({h.wire, h.calibration, h.tdc, +1, h.hit});
            site.candidates.push_back({h.wire, h.calibration, h.tdc, -1, h.hit});
          }
        }
        if (!site.candidates.empty()) {
          station_has_hit = true;
          sites.push_back(std::move(site));
        }
      }
      return road_stop::tracker_end;
    }

    /**
     * @brief The road around a set of states (the seed, or the smoothed states of a fit).
     *
     * The anchors are sorted by z; the walk starts from the first one (smallest z). Downstream (towards larger z) it
     * visits the planes at or after it in z order, upstream the planes before it in reverse order. On each plane with
     * available hits the current state is propagated to the plane (field and material, hypothesis particle); the hits
     * of the plane that pass the distance gate and the time gate (in_distance_gate(), in_closed_interval() with the
     * predicted time) make a site, each hit with its two side candidates (id: the position of the hit in the store). A
     * plane without gated hit has no site: it is crossed. When the walk passes an anchor, the current state becomes
     * that anchor, whose covariance is the narrower one of a fit.
     *
     * A direction stops: at the end of the planes; when more than max_missing_stations consecutive stations have no
     * gated hit and no anchor is ahead; when a propagation fails and no anchor is ahead (otherwise the walk resumes at
     * the next anchor). Stations are counted when the walk leaves them, those without any plane with hits included.
     * With max_stations > 0 a direction also stops when it enters the station after its first max_stations stations,
     * the station of the start included.
     *
     * @param anchors   States to start from, at least one; their direction is the direction of motion
     * @param planes    The wire planes, ordered by increasing z (plane_list)
     * @param hits      The hits of the window
     * @param available Flag of each hit of the window: whether the road may use it
     * @param setup     Field, material and step
     * @param particle Particle of the propagation
     * @param cfg       Settings (gates and max_missing_stations)
     * @param max_stations Stations walked at most in each direction, the start station included; 0: no limit
     * @pre cfg passes check(): its owner, the module or the global that reads the configuration, checks it there
     * @throws std::invalid_argument if there is no anchor, max_stations is negative, or a hit is on a plane that is not
     *         in planes
     */
    road build_road(const std::vector<state>& anchors, const plane_list& planes, const window_hits& hits,
                    const std::vector<bool>& available, const kf::propagation_setup& setup,
                    const sand::particle& particle, const road_config& cfg, int max_stations = 0) {
      if (anchors.empty()) {
        UFW_EXCEPT(std::invalid_argument, "sand::tracker::finding::build_road: no state to start from.");
      }
      auto sorted = anchors;
      std::stable_sort(sorted.begin(), sorted.end(), [](const state& a, const state& b) { return a.z < b.z; });
      auto const by_plane = hits_by_plane(hits, available, planes.size());
      auto const first =
          std::lower_bound(planes.begin(), planes.end(), sorted.front().z,
                           [](const sand::geoinfo::tracker_info::plane* p, double z) { return p->z < z; })
          - planes.begin();
      std::vector<std::size_t> down, up;
      for (auto p = static_cast<std::size_t>(first); p < planes.size(); ++p) {
        down.push_back(p);
      }
      for (auto p = static_cast<std::size_t>(first); p > 0; --p) {
        up.push_back(p - 1);
      }
      road out;
      std::vector<state> const ahead(sorted.begin() + 1, sorted.end());
      if (max_stations < 0) {
        UFW_EXCEPT(
            std::invalid_argument,
            fmt::format("sand::tracker::finding::build_road: max_stations is {}, it must be >= 0.", max_stations));
      }
      out.downstream =
          walk(sorted.front(), down, ahead, +1, planes, hits, by_plane, setup, particle, cfg, max_stations, out.sites);
      out.upstream =
          walk(sorted.front(), up, {}, -1, planes, hits, by_plane, setup, particle, cfg, max_stations, out.sites);
      std::stable_sort(out.sites.begin(), out.sites.end(),
                       [](const kf::site& a, const kf::site& b) { return a.z < b.z; });
      return out;
    }

    /// The hits of a road, as store positions
    std::set<std::size_t> road_hits(const road& r) {
      std::set<std::size_t> out;
      for (auto const& s : r.sites) {
        for (auto const& c : s.candidates) {
          out.insert(c.id);
        }
      }
      return out;
    }

  } // namespace

  std::optional<candidate> road_daf(const seed& sd, const plane_list& planes, const window_hits& hits,
                                    const std::vector<bool>& available, const kf::fit_setup& setup,
                                    const sand::particle& particle, kf::fit_direction dir, const road_config& cfg) {
    auto const seed_state = seeding::to_kalman_state(sd);
    std::vector<state> anchors{seed_state};
    std::optional<candidate> best;
    std::set<std::size_t> previous;
    for (int pass = 0; pass < cfg.passes; ++pass) {
      auto r = build_road(anchors, planes, hits, available, setup.propagation, particle, cfg,
                          pass == 0 ? cfg.first_stations : 0);
      UFW_DEBUG("sand::tracker::finding::road_daf: pass {}: {} sites from z {} to {}, stops downstream {} upstream {}",
                pass, r.sites.size(), r.sites.empty() ? 0. : r.sites.front().z, r.sites.empty() ? 0. : r.sites.back().z,
                static_cast<int>(r.downstream), static_cast<int>(r.upstream));
      // 6 parameters: at least 7 sites for one degree of freedom
      if (r.sites.size() < kf::s_min_measurements) {
        break;
      }
      auto const these = road_hits(r);
      if (pass > 0 && these == previous) {
        break;
      }
      // Along the motion: z increasing for a particle moving towards larger z
      bool const forward = (seed_state.motion == z_direction::downstream) == (dir == kf::fit_direction::along_motion);
      if (!forward) {
        std::reverse(r.sites.begin(), r.sites.end());
      }
      candidate c;
      c.direction        = dir;
      c.track.particle   = particle;
      c.track.sites      = std::move(r.sites);
      // The prior: the seed in the first pass, then the smoothed state of the previous fit closest to the new first
      // site. It is moved to the first site of the fit order, as daf_fit() expects it: far from it, the covariance
      // that the final pass inflates would be transported over that distance in every pass
      double const z_first = c.track.sites.front().z;
      state from           = seed_state;
      if (pass > 0) {
        auto const& st = best->track.fit.states;
        from           = std::abs(st.back().z - z_first) < std::abs(st.front().z - z_first) ? st.back() : st.front();
      }
      auto const moved = propagate_to(from, z_first, particle, setup.propagation);
      if (!moved) {
        c.prior   = from;
        c.outcome = {kf::daf_status::propagation_failed, "the propagation of the prior to the first site failed"};
      } else {
        c.prior   = moved->state;
        c.outcome = kf::daf_fit(c.track, c.prior, setup, dir);
      }
      if (!c.outcome.ok()) {
        if (!best) {
          best = std::move(c);
        }
        break;
      }
      anchors  = c.track.fit.states;
      previous = these;
      best     = std::move(c);
    }
    return best;
  }

} // namespace sand::tracker::finding
