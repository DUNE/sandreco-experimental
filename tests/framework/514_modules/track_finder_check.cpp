#include <tracker/spill_slice.h>
#include <tracker/track_candidate.h>
#include <tracker/wire_hit.h>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cstddef>
#include <map>
#include <set>
#include <vector>

namespace sand::test {

  /**
   * Checks the candidates of sand::tracker::track_finder against the hits and the slices of their context, without its
   * algorithm:
   * - the hits of a candidate are sorted, each once, all in its slice and on at least `min_wires` distinct wires;
   * - unless `allow_shared_hits`, no hit is on two candidates;
   * - its state is on the last plane along the motion with a hit of it, with positive variances;
   * - it is followed as a pion;
   * - context k has exactly candidates[k] candidates: the counts are pinned, so that a change of the finder that
   *   changes them is seen and its numbers reviewed.
   *
   * Configuration: `min_wires` and `allow_shared_hits`, those of the finder; `candidates`, one count per context.
   */
  class track_finder_check : public ufw::process {
   public:
    track_finder_check()
      : process({{"hits", "sand::tracker::tracker_hits"},
                 {"slices", "sand::tracker::spill_slices"},
                 {"candidates", "sand::tracker::track_candidates"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_min_wires  = cfg.at("min_wires");
      m_shared     = cfg.at("allow_shared_hits");
      m_candidates = cfg.at("candidates").get<std::vector<std::size_t>>();
    }

    void run() override;

   private:
    std::size_t m_min_wires{0};
    bool m_shared{false};
    std::vector<std::size_t> m_candidates;
  };

  namespace {

    using sand::tracker::state;
    using sand::tracker::track_candidate;
    using sand::tracker::tracker_hits;

    void check_state(const track_candidate& candidate, const tracker_hits& hits,
                     const sand::geoinfo::tracker_info& tracker) {
      bool on_a_plane = false;
      for (auto const& key : candidate.hits) {
        auto const& wire = tracker.wire_at(hits[key.get()].channel());
        double const z   = tracker.planes(*wire.parent)[tracker.place(wire).plane_index].z;
        on_a_plane       = on_a_plane || z == candidate.state.z;
        UFW_ASSERT((z - candidate.state.z) * sign(candidate.state.motion) <= 0., "A hit at z = {} is after the state.",
                   z);
      }
      UFW_ASSERT(on_a_plane, "The state, at z = {}, is not on a plane of the hits.", candidate.state.z);
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        UFW_ASSERT(candidate.state.cov(i, i) > 0., "The variance {} of the state is not positive.", i);
      }
    }

  } // namespace

  void track_finder_check::run() {
    auto const context     = ufw::context::current()->id();
    auto const& hits       = get<tracker_hits>("hits");
    auto const& slices     = get<sand::tracker::spill_slices>("slices");
    auto const& candidates = get<sand::tracker::track_candidates>("candidates");
    auto const& tracker    = instance<sand::geoinfo>().tracker();

    std::map<std::size_t, std::size_t> slice_of;
    for (std::size_t i = 0; i < slices.size(); ++i) {
      for (auto const& key : slices[i].hits) {
        slice_of.emplace(key.get(), i);
      }
    }
    std::set<std::size_t> used;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
      auto const& candidate = candidates[i];
      std::set<std::size_t> hits_seen, wires;
      for (auto const& key : candidate.hits) {
        std::size_t const hit = key.get();
        UFW_ASSERT(hit < hits.size(), "Context {}: candidate {} has hit {} of {}.", context, i, hit, hits.size());
        UFW_ASSERT(hits_seen.empty() || hit > *hits_seen.rbegin(),
                   "Context {}: the hits of candidate {} are not sorted.", context, i);
        auto const slice = slice_of.find(hit);
        UFW_ASSERT(slice != slice_of.end() && slice->second == candidate.slice,
                   "Context {}: hit {} of candidate {} is not in its slice {}.", context, hit, i, candidate.slice);
        UFW_ASSERT(used.insert(hit).second || m_shared, "Context {}: hit {} of candidate {} is on another one.",
                   context, hit, i);
        hits_seen.insert(hit);
        wires.insert(hits[hit].channel().raw);
      }
      UFW_ASSERT(wires.size() >= m_min_wires, "Context {}: candidate {} has {} wires.", context, i, wires.size());
      UFW_ASSERT(candidate.particle == 211, "Context {}: candidate {} has the particle {}.", context, i,
                 candidate.particle);
      check_state(candidate, hits, tracker);
      UFW_INFO("Context {}: candidate {} in slice {}, {} hits, q/p {:.6g}.", context, i, candidate.slice,
               candidate.hits.size(), candidate.state.qop());
    }
    UFW_ASSERT(context < m_candidates.size() && candidates.size() == m_candidates[context],
               "Context {}: {} candidates, {} expected.", context, candidates.size(),
               context < m_candidates.size() ? m_candidates[context] : 0);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::track_finder_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::track_finder_check)
