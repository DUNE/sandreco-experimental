#include <tracker/digi.h>
#include <tracker/spill_slice.h>
#include <tracker/track_candidate.h>
#include <tracker/wire_hit.h>

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <set>
#include <vector>

namespace sand::test {

  /**
   * Checks the candidates of sand::tracker::ideal_candidates (507_tracker_ideal_candidates.json) against the truth of
   * the digits. For each candidate:
   * - its hits are sorted, each once, at least `min_hits`, all of one particle, which is not an electron and has no
   *   other candidate; they are the first ones of the particle along its motion;
   * - the particle code is 2212 for a proton and 211 for any other particle;
   * - the state is on the plane of the last hit, moves from the first hit towards the last, and is within 6 errors of
   *   the true one at the first hit on that plane;
   * - the slice contains the last hit.
   * Context k has exactly candidates[k] candidates.
   *
   * Configuration: `min_hits` as in the module; `candidates`, one count per context.
   */
  class ideal_candidates_check : public ufw::process {
   public:
    ideal_candidates_check()
      : process({{"digi", "sand::tracker::digits"},
                 {"slices", "sand::tracker::spill_slices"},
                 {"candidates", "sand::tracker::track_candidates"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_min_hits   = cfg.at("min_hits").get<std::size_t>();
      m_candidates = cfg.at("candidates").get<std::vector<std::size_t>>();
    }

    void run() override;

   private:
    std::size_t m_min_hits{};
    std::vector<std::size_t> m_candidates;
  };

  namespace {

    using sand::tracker::state;
    using sand::tracker::mc_truth::plane_crossing;

    bool within_six_errors(const state& smeared, const plane_crossing& exact) {
      double const truth[state::s_dim] = {exact.x, exact.y, exact.tx, exact.ty, exact.qop, exact.t};
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        double const error = std::sqrt(smeared.cov(i, i));
        if (!(error > 0. && std::abs(smeared.par[i] - truth[i]) < 6. * error)) {
          return false;
        }
      }
      return true;
    }

    bool contains(const sand::tracker::spill_slice& slice, std::size_t hit) {
      for (auto const& key : slice.hits) {
        if (key.get() == hit) {
          return true;
        }
      }
      return false;
    }

  } // namespace

  void ideal_candidates_check::run() {
    auto const context     = ufw::context::current()->id();
    auto const& digits     = get<sand::tracker::digits>("digi");
    auto const& slices     = get<sand::tracker::spill_slices>("slices");
    auto const& candidates = get<sand::tracker::track_candidates>("candidates");
    auto const& geometry   = instance<sand::geoinfo>();
    auto const& tracker    = geometry.tracker();
    auto const truth       = sand::tracker::mc_truth::make_event_truth(instance<sand::edep_reader>(), digits, geometry,
                                                                       *instance<sand::root_tgeomanager>().navigator(),
                                                                       instance<sand::particle_table>());
    auto const plane_z     = [&](std::size_t hit) {
      auto const& wire = tracker.wire_at(digits[hit].channel());
      return tracker.planes(*wire.parent)[tracker.place(wire).plane_index].z;
    };

    std::set<int> particles_seen;
    for (std::size_t n = 0; n < candidates.size(); ++n) {
      auto const& candidate = candidates[n];
      std::vector<std::size_t> hits;
      for (auto const& key : candidate.hits) {
        UFW_ASSERT(hits.empty() || key.get() > hits.back(), "Context {}: the hits of candidate {} are not sorted.",
                   context, n);
        hits.push_back(key.get());
      }
      UFW_ASSERT(hits.size() >= m_min_hits, "Context {}: candidate {} has {} hits.", context, n, hits.size());

      auto const* particle = truth.find(truth.digits[hits.front()].owner);
      UFW_ASSERT(particle != nullptr && !sand::is_electron(particle->pdg),
                 "Context {}: the first hit of candidate {} is not of a charged particle to follow.", context, n);
      UFW_ASSERT(particles_seen.insert(particle->track_id).second, "Context {}: particle {} has two candidates.",
                 context, particle->track_id);
      UFW_ASSERT(hits.size() <= particle->digits.size(), "Context {}: candidate {} has more hits than its particle.",
                 context, n);
      std::vector<std::size_t> first_hits(particle->digits.begin(), particle->digits.begin() + hits.size());
      std::size_t const last    = first_hits.back(); // along the motion
      double const length       = plane_z(last) - plane_z(first_hits.front());
      std::size_t on_last_plane = 0;
      while (plane_z(first_hits[on_last_plane]) != plane_z(last)) {
        ++on_last_plane;
      }
      std::sort(first_hits.begin(), first_hits.end());
      UFW_ASSERT(hits == first_hits, "Context {}: candidate {} does not have the first hits of particle {}.", context,
                 n, particle->track_id);

      int const expected = std::abs(particle->pdg) == 2212 ? 2212 : 211;
      UFW_ASSERT(candidate.particle == expected, "Context {}: candidate {} of PDG {} is followed as {}.", context, n,
                 particle->pdg, candidate.particle);
      auto const& exact = particle->digit_states[on_last_plane];
      UFW_ASSERT(exact.has_value() && candidate.state.z == plane_z(last),
                 "Context {}: the state of candidate {} is not on the plane of its last hit.", context, n);
      UFW_ASSERT(sign(candidate.state.motion) * length >= 0.,
                 "Context {}: the state of candidate {} moves against the order of its hits.", context, n);
      UFW_ASSERT(within_six_errors(candidate.state, *exact),
                 "Context {}: the state of candidate {} is more than 6 errors away from the true one.", context, n);
      UFW_ASSERT(candidate.slice < slices.size() && contains(slices[candidate.slice], last),
                 "Context {}: the last hit of candidate {} is not in its slice.", context, n);
      UFW_INFO("Context {}: candidate {} of PDG {}, {} of {} hits.", context, n, particle->pdg, hits.size(),
               particle->digits.size());
    }
    UFW_ASSERT(context < m_candidates.size() && candidates.size() == m_candidates[context],
               "Context {}: {} candidates, {} expected.", context, candidates.size(),
               context < m_candidates.size() ? m_candidates[context] : 0);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ideal_candidates_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ideal_candidates_check)
