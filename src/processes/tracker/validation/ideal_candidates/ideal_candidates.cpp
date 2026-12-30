#include "ideal_candidates.hpp"

#include <common/utils/settings_reader.h>
#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>
#include <tracker/digi.h>
#include <tracker/spill_slice.h>
#include <tracker/wire_hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <string_view>
#include <vector>

namespace sand::tracker {

  /**
   * \class sand::tracker::ideal_candidates
   *
   * \brief Track candidates of the true charged particles, with the hits assigned by the Monte Carlo truth: the input
   *        that a perfect track finder would give to the fit.
   *
   * For the validation only: it reads the Monte Carlo truth, which does not exist on real data. The fit of the tracks
   * reads its candidates or those of sand::tracker::track_finder in the same way.
   *
   * One candidate for each charged particle, in increasing track id, except electrons and positrons:
   * - **hits**: the hits whose TDC was set by the particle, along its motion, up to the plane before it turns back in
   *   z. A particle with fewer than `min_hits` of them has no candidate;
   * - **state**: the true one on the plane of the last hit, moved by one Gaussian error for each parameter; the
   *   covariance is diagonal, with the squares of the same errors. It is taken at the first hit on that plane, because
   *   a particle that curls there can have turned back at the last one, and its direction of motion is the one along
   *   the hits. A particle without a true state there (at rest, or moving parallel to the plane) has no candidate, and
   *   is counted in the log;
   * - **slice**: that of the last hit;
   * - **particle**: the proton for a proton, the pion for any other particle.
   *
   * The errors come from the random engine of the framework, which is one for the whole job: this module changes the
   * random numbers of the modules after it, and of the next events.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key.
   *
   * | Name                    | Type     | Unit | Range | Description                    |
   * |-------------------------|----------|------|-------|--------------------------------|
   * | `min_hits`              | `int`    | hits | >= 1  | Least hits of a candidate      |
   * | `smearing.position`     | `double` | mm   | > 0   | Error of x and y               |
   * | `smearing.slope`        | `double` |      | > 0   | Error of tx and ty             |
   * | `smearing.qop_relative` | `double` |      | > 0   | Error of q/p, over \|q/p\|     |
   * | `smearing.time`         | `double` | ns   | > 0   | Error of t                     |
   *
   * Reference values:
   *
   * | Name                    | Reference | Justification                                   |
   * |-------------------------|-----------|-------------------------------------------------|
   * | `min_hits`              | 7         | 6 parameters + 1: the least for ndf >= 1        |
   * | `smearing.position`     | 1.0       | The value of sand::tracker::ideal_tracks        |
   * | `smearing.slope`        | 0.01      | The value of sand::tracker::ideal_tracks        |
   * | `smearing.qop_relative` | 0.1       | The value of sand::tracker::ideal_tracks        |
   * | `smearing.time`         | 2.0       | The value of sand::tracker::ideal_tracks        |
   *
   * \subsection Dependencies
   * | Type                     | Comment                                             |
   * |--------------------------|-----------------------------------------------------|
   * | `sand::edep_reader`      | Truth of the event, a local of "contexts"           |
   * | `sand::geoinfo`          | Planes and wires of the tracker                     |
   * | `sand::root_tgeomanager` | Read by the truth of the particles                  |
   * | `sand::particle_table`   | Charges of the true particles                       |
   *
   * \subsection Requirements
   * | Name     | Type                          | Comment                                                  |
   * |----------|-------------------------------|----------------------------------------------------------|
   * | `digi`   | `sand::tracker::digits`       | Digits of the tracker, with their truth                  |
   * | `hits`   | `sand::tracker::tracker_hits` | `tracker_hits_store`, made from these digits             |
   * | `slices` | `sand::tracker::spill_slices` | The slices of the hits, from sand::tracker::spill_slicer |
   *
   * \subsection Products
   * | Name         | Type                              | Comment                     |
   * |--------------|-----------------------------------|-----------------------------|
   * | `candidates` | `sand::tracker::track_candidates` | The candidates, see above   |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::ideal_candidates" : {
   *     "min_hits" : 7,
   *     "smearing" : { "position" : 1.0, "slope" : 0.01, "qop_relative" : 0.1, "time" : 2.0 }
   *   },
   *   "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "slices" : "tracker_slices" },
   *   "prods" : { "candidates" : "ideal_candidates" }
   * }
   * \endcode
   */
  ideal_candidates::ideal_candidates()
    : process({{"digi", "sand::tracker::digits"},
               {"hits", "sand::tracker::tracker_hits"},
               {"slices", "sand::tracker::spill_slices"}},
              {{"candidates", "sand::tracker::track_candidates"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::ideal_candidates";

    constexpr int s_pion   = 211;  // PDG code
    constexpr int s_proton = 2212; // PDG code

    double plane_z(const wire_hit& hit, const geoinfo::tracker_info& tracker) {
      auto const& wire = tracker.wire_at(hit.channel());
      return tracker.planes(*wire.parent)[tracker.place(wire).plane_index].z;
    }

    // The positions of the hits of the particle along its motion, up to the plane before it turns back in z. The
    // position of a hit in the store is that of its digit
    std::vector<std::size_t> hits_until_turning_back(const mc_truth::particle_truth& particle, const tracker_hits& hits,
                                                     const geoinfo::tracker_info& tracker) {
      std::vector<std::size_t> hits_on_track;
      double last_z    = 0.;
      double last_step = 0.; // between two planes; 0 on the first plane
      for (std::size_t const position : particle.digits) {
        double const z        = plane_z(hits[position], tracker);
        double const step     = hits_on_track.empty() ? 0. : z - last_z;
        bool const turns_back = step * last_step < 0.;
        if (turns_back) {
          break;
        }
        if (step != 0.) {
          last_step = step;
        }
        last_z = z;
        hits_on_track.push_back(position);
      }
      return hits_on_track;
    }

    // The first hit on the last plane, by its place along the motion. The particle can turn back at the later ones
    std::size_t first_on_last_plane(const std::vector<std::size_t>& hits_on_track, const tracker_hits& hits,
                                    const geoinfo::tracker_info& tracker) {
      double const last_z = plane_z(hits[hits_on_track.back()], tracker);
      std::size_t first   = hits_on_track.size() - 1;
      while (first > 0 && plane_z(hits[hits_on_track[first - 1]], tracker) == last_z) {
        --first;
      }
      return first;
    }

    // The motion along the hits. The true state on the last plane can already have the opposite one
    z_direction motion_along(const std::vector<std::size_t>& hits_on_track, const mc_truth::plane_crossing& last,
                             const tracker_hits& hits, const geoinfo::tracker_info& tracker) {
      double const length =
          plane_z(hits[hits_on_track.back()], tracker) - plane_z(hits[hits_on_track.front()], tracker);
      bool const on_one_plane = length == 0.;
      bool const downstream   = on_one_plane ? last.direction > 0 : length > 0.;
      return downstream ? z_direction::downstream : z_direction::upstream;
    }

    // The true state, without errors
    state exact_state(const mc_truth::plane_crossing& last, z_direction motion) {
      state exact;
      exact.z      = last.z;
      exact.par    = state::vector_t(last.x, last.y, last.tx, last.ty, last.qop, last.t);
      exact.motion = motion;
      return exact;
    }

    // The index of the slice of a hit: every hit is in one
    std::size_t slice_of(std::size_t position, const spill_slices& slices) {
      for (std::size_t i = 0; i < slices.size(); ++i) {
        for (auto const& key : slices[i].hits) {
          if (key.get() == position) {
            return i;
          }
        }
      }
      UFW_ERROR("{}: hit {} is in no slice: the slices must be made from these hits.", s_name, position);
    }

    std::vector<tracker_hits_index> sorted_keys_of(std::vector<std::size_t> positions, const tracker_hits& hits) {
      std::sort(positions.begin(), positions.end());
      std::vector<tracker_hits_index> keys;
      for (std::size_t const position : positions) {
        keys.push_back(hits.key(position));
      }
      return keys;
    }

    // The particle a track finder would use to follow this one
    int followed_as(int pdg) { return std::abs(pdg) == s_proton ? s_proton : s_pion; }

  } // namespace

  void ideal_candidates::configure(const ufw::config& cfg) {
    namespace su = sand::utils;
    process::configure(cfg);
    m_min_hits           = su::integer<std::size_t>(cfg, s_name, "min_hits");
    m_sigma_position     = su::number(cfg, s_name, "smearing.position");
    m_sigma_slope        = su::number(cfg, s_name, "smearing.slope");
    m_sigma_qop_relative = su::number(cfg, s_name, "smearing.qop_relative");
    m_sigma_time         = su::number(cfg, s_name, "smearing.time");
    su::check(s_name,
              su::first({su::integer("min_hits", m_min_hits, std::size_t{1}, std::numeric_limits<std::size_t>::max()),
                         su::number("smearing.position", m_sigma_position, 0., false),
                         su::number("smearing.slope", m_sigma_slope, 0., false),
                         su::number("smearing.qop_relative", m_sigma_qop_relative, 0., false),
                         su::number("smearing.time", m_sigma_time, 0., false)}));
  }

  /// \brief Makes the candidates of the true charged particles of the event.
  void ideal_candidates::run() {
    auto const& digits = get<sand::tracker::digits>("digi");
    auto const& hits   = get<tracker_hits>("hits");
    auto const& slices = get<spill_slices>("slices");
    auto& candidates   = set<track_candidates>("candidates");
    candidates.clear();
    if (hits.size() != digits.size()) {
      UFW_ERROR("{}: {} hits and {} digits: the hits must be made from these digits.", s_name, hits.size(),
                digits.size());
    }
    auto const& geometry = instance<sand::geoinfo>();
    auto const& tracker  = geometry.tracker();
    auto const truth =
        mc_truth::make_event_truth(instance<sand::edep_reader>(), digits, geometry,
                                   *instance<sand::root_tgeomanager>().navigator(), instance<sand::particle_table>());

    for (auto const& particle : truth.particles) {
      auto const hits_on_track = hits_until_turning_back(particle, hits, tracker);
      if (sand::is_electron(particle.pdg) || hits_on_track.size() < m_min_hits) {
        continue;
      }
      auto const& crossing = particle.digit_states[first_on_last_plane(hits_on_track, hits, tracker)];
      if (!crossing) {
        ++m_without_state;
        continue;
      }
      auto const motion = motion_along(hits_on_track, *crossing, hits, tracker);
      candidates.push_back({smear(exact_state(*crossing, motion)), slice_of(hits_on_track.back(), slices),
                            sorted_keys_of(hits_on_track, hits), followed_as(particle.pdg)});
    }
    m_candidates += candidates.size();
    UFW_INFO("{}: {} candidates in this event; in the job {} candidates, and {} particles without a true state on "
             "their last plane.",
             s_name, candidates.size(), m_candidates, m_without_state);
  }

  state ideal_candidates::smear(state smeared) const {
    double const sigma_qop = m_sigma_qop_relative * std::abs(smeared.qop());
    state::vector_t const sigma(m_sigma_position, m_sigma_position, m_sigma_slope, m_sigma_slope, sigma_qop,
                                m_sigma_time);
    std::normal_distribution<double> gauss(0., 1.);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      smeared.par[i] += sigma[i] * gauss(random_engine());
      smeared.cov(i, i) = sigma[i] * sigma[i];
    }
    return smeared;
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::ideal_candidates)
