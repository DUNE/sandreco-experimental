#include "track_fitter.hpp"

#include "filter_and_smooth.hpp"
#include "fit_plane.hpp"

#include <common/utils/settings_reader.h>
#include <geoinfo/geoinfo.hpp>
#include <particle_table/particle_table.hpp>
#include <tracker/track_candidate.h>
#include <tracker/wire_hit.h>
#include <tracker_calibration/tracker_calibration.hpp>
#include <tracker_kalman/tracker_kalman.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <map>
#include <string_view>

namespace sand::tracker {

  /**
   * \class sand::tracker::track_fitter
   *
   * \brief Turns every track candidate into a track, fitted as a muon, as a pion and as a proton.
   *
   * For each candidate, always from its last plane upstream:
   * 1. it decides on which side of each wire the track passes, and how much each hit belongs to it, with some fits that
   *    follow the hits more and more strictly (annealing.hpp). They use the particle of the candidate;
   * 2. it fits the track three times (filter_and_smooth.hpp), with those weights fixed. The fits start from the track
   *    just found, with errors so wide that the start does not count;
   * 3. it writes the track. A fit that failed has the reason, and no states.
   *
   * A candidate is discarded, and counted in the log, if the first step or all the three fits fail. The particle is not
   * chosen here, and no hit is added. See docs/tracker/pattern_recognition.md, section "Track fit".
   *
   * \subsection Configuration
   * Every key is required, and an unknown key is an error.
   *
   * | Name                    | Type       | Range | Description                                                   |
   * |-------------------------|------------|-------|---------------------------------------------------------------|
   * | `temperatures`          | `double[]` | > 0   | One fit of the first step for each, from the highest          |
   * | `chi2_cut`              | `double`   | > 0   | A hit with a larger chi2 does not belong to the track         |
   * | `max_iterations`        | `int`      | >= 0  | Most fits of the first step after those of the temperatures   |
   * | `convergence_threshold` | `double`   | > 0   | The weights are final when none changes by more               |
   * | `prior_scale`           | `double`   | >= 1  | Factor on the covariance at the start of the three fits       |
   *
   * Reference values:
   *
   * | Name                    | Reference                        | Justification                                |
   * |-------------------------|----------------------------------|----------------------------------------------|
   * | `temperatures`          | [81.0, 81.0, 9.0, 4.0, 1.0, 1.0] | From 9 sigma to 1; docs/kalman/daf.md        |
   * | `chi2_cut`              | 9.0                              | 3 sigma, 1 degree of freedom                 |
   * | `max_iterations`        | 10                               | Hand-chosen                                  |
   * | `convergence_threshold` | 0.001                            | Hand-chosen: far below the effect of a hit   |
   * | `prior_scale`           | 10000.0                          | Errors 100 times wider: the start is free    |
   *
   * \subsection Dependencies
   * | Type                                 | Comment                               |
   * |--------------------------------------|---------------------------------------|
   * | `sand::geoinfo`                      | The wires and their planes            |
   * | `sand::tracker::tracker_calibration` | The time resolution of the wires      |
   * | `sand::tracker::tracker_kalman`      | The propagation and the expected TDCs |
   * | `sand::particle_table`               | The masses                            |
   *
   * \subsection Requirements
   * | Name         | Type                              | Comment                                               |
   * |--------------|-----------------------------------|-------------------------------------------------------|
   * | `hits`       | `sand::tracker::tracker_hits`     | `tracker_hits_store`, from sand::tracker::hit_builder |
   * | `candidates` | `sand::tracker::track_candidates` | From sand::tracker::track_finder                      |
   *
   * \subsection Products
   * | Name     | Type                    | Comment                                                 |
   * |----------|-------------------------|---------------------------------------------------------|
   * | `tracks` | `sand::tracker::tracks` | In the order of the candidates, without the discarded   |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::track_fitter" : { "temperatures" : [81.0, 81.0, 9.0, 4.0, 1.0, 1.0], "chi2_cut" : 9.0,
   *     "max_iterations" : 10, "convergence_threshold" : 0.001, "prior_scale" : 10000.0 },
   *   "reqs" : { "hits" : "tracker_hits_store", "candidates" : "tracker_candidates" },
   *   "prods" : { "tracks" : "tracker_tracks" }
   * }
   * \endcode
   */
  track_fitter::track_fitter()
    : process({{"hits", "sand::tracker::tracker_hits"}, {"candidates", "sand::tracker::track_candidates"}},
              {{"tracks", "sand::tracker::tracks"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::track_fitter";

    constexpr int s_fitted_particles[] = {13, 211, 2212}; // PDG codes: muon, pion, proton

    /// The hits of a candidate by plane, from the last plane along the motion: the order of the fits
    std::vector<fit_plane> planes_of(const track_candidate& candidate, const tracker_hits& hits,
                                     const geoinfo::tracker_info& tracker, const tracker_calibration& calibration) {
      std::map<std::size_t, fit_plane> planes_along_z;
      for (auto const& key : candidate.hits) {
        auto const& hit           = hits[key.get()];
        auto const& wire          = tracker.wire_at(hit.channel());
        std::size_t const along_z = tracker.place(wire).plane_along_z;
        double const sigma        = calibration.at(wire).time_resolution;
        auto& plane               = planes_along_z[along_z];
        plane.z                   = tracker.get_plane_by_z_order(along_z)->z;
        plane.hits.push_back({key, &wire, hit.tdc(), sigma * sigma, 0., 0.});
      }
      std::vector<fit_plane> planes;
      for (auto const& [along_z, plane] : planes_along_z) {
        planes.push_back(plane);
      }
      if (candidate.state.motion == z_direction::downstream) {
        std::reverse(planes.begin(), planes.end());
      }
      return planes;
    }

    /// The material crossed by the whole track, along the straight line of a state on its last plane
    double radiation_lengths_of(const state& at_last_plane, const std::vector<fit_plane>& planes,
                                const material_model& material) {
      return material.radiation_lengths(at_last_plane.position(), at_last_plane.direction(), planes.back().z);
    }

    double degrees_of_freedom(const std::vector<fit_plane>& planes) {
      double sum_of_weights = 0.;
      for (auto const& plane : planes) {
        for (auto const& hit : plane.hits) {
          sum_of_weights += hit.weight_left + hit.weight_right;
        }
      }
      return sum_of_weights - state::s_dim;
    }

    bool all_failed(const std::vector<track_fit>& fits) {
      for (auto const& fit : fits) {
        if (fit.failure.empty()) {
          return false;
        }
      }
      return true;
    }

    /// The planes are against the motion, the hits of a track along it
    std::vector<track_hit> hits_along_motion(const std::vector<fit_plane>& planes) {
      std::vector<track_hit> hits;
      for (auto plane = planes.rbegin(); plane != planes.rend(); ++plane) {
        for (auto const& hit : plane->hits) {
          auto const side = hit.weight_left >= hit.weight_right ? wire_side::left : wire_side::right;
          hits.push_back({hit.key, side, hit.weight_left + hit.weight_right});
        }
      }
      return hits;
    }

  } // namespace

  void track_fitter::configure(const ufw::config& cfg) {
    namespace su = sand::utils;
    process::configure(cfg);
    su::known_keys(cfg, s_name, {"temperatures", "chi2_cut", "max_iterations", "convergence_threshold", "prior_scale"});
    m_annealing.temperatures          = su::numbers(cfg, s_name, "temperatures");
    m_annealing.chi2_cut              = su::number(cfg, s_name, "chi2_cut");
    m_annealing.max_iterations        = su::integer<int>(cfg, s_name, "max_iterations");
    m_annealing.convergence_threshold = su::number(cfg, s_name, "convergence_threshold");
    m_prior_scale                     = su::number(cfg, s_name, "prior_scale");
    su::check(s_name, su::first({su::number("chi2_cut", m_annealing.chi2_cut, 0., false),
                                 su::integer("max_iterations", m_annealing.max_iterations, 0),
                                 su::number("convergence_threshold", m_annealing.convergence_threshold, 0., false),
                                 su::number("prior_scale", m_prior_scale, 1., true)}));
    if (m_annealing.temperatures.empty()) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: 'temperatures' must have at least one number.", s_name));
    }
    for (double const temperature : m_annealing.temperatures) {
      su::check(s_name, su::number("temperatures", temperature, 0., false));
    }
  }

  void track_fitter::run() {
    auto const& hits        = get<tracker_hits>("hits");
    auto const& candidates  = get<track_candidates>("candidates");
    auto& output            = set<tracks>("tracks");
    auto const& tracker     = instance<geoinfo>().tracker();
    auto const& calibration = instance<tracker_calibration>();
    auto const& kalman      = instance<tracker_kalman>();
    output.clear();
    for (auto const& candidate : candidates) {
      ++m_candidates;
      auto planes                    = planes_of(candidate, hits, tracker, calibration);
      double const radiation_lengths = radiation_lengths_of(candidate.state, planes, kalman.propagation().material);
      auto const& followed_as        = instance<particle_table>().at(candidate.particle);
      auto const annealed = anneal(planes, candidate.state, followed_as, radiation_lengths, m_annealing, kalman);
      if (!annealed.failure.empty()) {
        ++m_failed_annealings;
        UFW_DEBUG("{}: candidate discarded, annealing: {}.", s_name, annealed.failure);
        continue;
      }
      auto const fits = fit_as_every_particle(planes, annealed, radiation_lengths);
      if (all_failed(fits)) {
        ++m_without_fit;
        for (auto const& fit : fits) {
          UFW_DEBUG("{}: candidate discarded, fit as {}: {}.", s_name, fit.particle, fit.failure);
        }
        continue;
      }
      output.push_back({candidate.slice, hits_along_motion(planes), fits});
    }
    UFW_INFO("{}: {} tracks in this event; in the job {} candidates, {} discarded because the annealing failed and {} "
             "because every fit failed.",
             s_name, output.size(), m_candidates, m_failed_annealings, m_without_fit);
  }

  std::vector<track_fit> track_fitter::fit_as_every_particle(const std::vector<fit_plane>& planes,
                                                             const smoothed_track& annealed, double radiation_lengths) {
    state start = annealed.states.front();
    start.cov *= m_prior_scale;
    std::vector<track_fit> fits;
    for (int const pdg : s_fitted_particles) {
      auto const& particle = instance<particle_table>().at(pdg);
      auto const fitted =
          filter_and_smooth(planes, start, particle, radiation_lengths, 1., &annealed, instance<tracker_kalman>());
      track_fit fit;
      fit.particle = pdg;
      fit.failure  = fitted.failure;
      if (fitted.failure.empty()) {
        fit.states.assign(fitted.states.rbegin(), fitted.states.rend()); // along the motion
        fit.chi2 = fitted.chi2;
        fit.ndf  = degrees_of_freedom(planes);
      }
      fits.push_back(fit);
    }
    return fits;
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::track_fitter)
