#include <tracker/wire_hit.h>
#include <tracker/spill_slice.h>
#include <tracker/track.h>
#include <tracker/track_candidate.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the tracks of sand::tracker::track_finder against the hits and the slices of their context,
   * without its algorithm:
   * - every track is fitted (status ok) with the pion hypothesis (`fit_hypothesis`, 211), along the motion, passes
   *   sand::tracker::track::validate(), and has ndf >= 1 and chi2 / ndf at most `max_chi2_ndf`;
   * - its sites are ordered along the motion (z times z_direction increasing), each with at least one hit;
   * - its hits are all in one slice and on at least `min_wires` distinct wires;
   * - unless `allow_shared_hits`, no hit is on two tracks;
   * - it has its candidate at the same position: the same hits, sorted and each once, their slice, the state of the
   *   last site along the motion, bit for bit, and the pion;
   * - context k has exactly tracks[k] tracks: the counts are pinned, so that a change of the finder that changes them
   *   is seen and its numbers reviewed.
   *
   * Configuration: `max_chi2_ndf`, `min_wires` and `allow_shared_hits`, those of the finder; `tracks`, one count per
   * context.
   */
  class track_finder_check : public ufw::process {
   public:
    track_finder_check()
      : process({{"hits", "sand::tracker::tracker_hits"},
                 {"slices", "sand::tracker::spill_slices"},
                 {"tracks", "sand::tracker::tracks"},
                 {"candidates", "sand::tracker::track_candidates"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_max_chi2_ndf = cfg.at("max_chi2_ndf");
      m_min_wires    = cfg.at("min_wires");
      m_shared       = cfg.at("allow_shared_hits");
      m_tracks       = cfg.at("tracks").get<std::vector<std::size_t>>();
    }

    void run() override;

   private:
    double m_max_chi2_ndf{0.};
    std::size_t m_min_wires{0};
    bool m_shared{false};
    std::vector<std::size_t> m_tracks;
  };

  namespace {

    // The state of a candidate is that of a site of a track, bit for bit
    bool same_state(const sand::tracker::state& state, const sand::tracker::track::site& site, int z_direction) {
      bool same = state.z == site.z && sign(state.motion) == z_direction;
      for (unsigned int i = 0; i < sand::tracker::state::s_dim; ++i) {
        same = same && state.par[i] == site.state[i];
        for (unsigned int j = 0; j <= i; ++j) {
          same = same && state.cov(i, j) == site.cov(i, j);
        }
      }
      return same;
    }

  } // namespace

  void track_finder_check::run() {
    using tt            = sand::tracker::track;
    auto const ctx      = ufw::context::current()->id();
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& slices  = get<sand::tracker::spill_slices>("slices");
    auto const& tracks  = get<sand::tracker::tracks>("tracks");
    auto const& candidates = get<sand::tracker::track_candidates>("candidates");
    UFW_ASSERT(candidates.size() == tracks.size(), "Context {}: {} candidates for {} tracks.", ctx, candidates.size(),
               tracks.size());

    std::map<std::size_t, std::size_t> slice_of;
    for (std::size_t i = 0; i < slices.size(); ++i) {
      for (auto const& k : slices[i].hits) {
        slice_of.emplace(k.get(), i);
      }
    }
    std::map<std::size_t, std::size_t> owner;
    for (std::size_t i = 0; i < tracks.size(); ++i) {
      auto const& t = tracks[i];
      t.validate();
      UFW_ASSERT(t.status == tt::fit_status::ok && t.fit_hypothesis == 211
                     && t.direction == tt::fit_direction::along_motion,
                 "Context {}: track {} has status {} hypothesis {} direction {}.", ctx, i, static_cast<int>(t.status),
                 t.fit_hypothesis, static_cast<int>(t.direction));
      UFW_ASSERT(t.ndf >= 1. && t.chi2 >= 0. && t.chi2 <= m_max_chi2_ndf * t.ndf,
                 "Context {}: track {} has chi2 {} ndf {}.", ctx, i, t.chi2, t.ndf);
      std::set<std::size_t> track_hits;
      std::set<std::size_t> wires;
      std::set<std::size_t> track_slices;
      for (std::size_t s = 0; s < t.sites.size(); ++s) {
        auto const& site = t.sites[s];
        UFW_ASSERT(!site.hits.empty(), "Context {}: site {} of track {} has no hit.", ctx, s, i);
        UFW_ASSERT(s == 0 || (site.z - t.sites[s - 1].z) * t.z_direction > 0.,
                   "Context {}: the sites of track {} are not ordered along the motion.", ctx, i);
        for (auto const& h : site.hits) {
          auto const key = h.hit.get();
          UFW_ASSERT(key < hits.size(), "Context {}: track {} has hit {} of {}.", ctx, i, key, hits.size());
          auto const w = slice_of.find(key);
          UFW_ASSERT(w != slice_of.end(), "Context {}: hit {} of track {} is in no slice.", ctx, key, i);
          track_slices.insert(w->second);
          track_hits.insert(key);
          wires.insert(hits[key].channel().raw);
        }
      }
      UFW_ASSERT(track_slices.size() == 1, "Context {}: track {} has hits in {} slices.", ctx, i, track_slices.size());
      UFW_ASSERT(wires.size() >= m_min_wires, "Context {}: track {} has {} wires.", ctx, i, wires.size());
      for (auto key : track_hits) {
        auto const [it, fresh] = owner.emplace(key, i);
        UFW_ASSERT(m_shared || fresh, "Context {}: hit {} is on tracks {} and {}.", ctx, key, it->second, i);
      }
      auto const& candidate = candidates[i];
      std::vector<std::size_t> candidate_hits;
      for (auto const& key : candidate.hits) {
        candidate_hits.push_back(key.get());
      }
      // The set is sorted, with each hit once
      UFW_ASSERT(candidate_hits == std::vector<std::size_t>(track_hits.begin(), track_hits.end()),
                 "Context {}: candidate {} does not have the hits of its track.", ctx, i);
      UFW_ASSERT(candidate.slice == *track_slices.begin(), "Context {}: candidate {} is in slice {}, its hits in {}.",
                 ctx, i, candidate.slice, *track_slices.begin());
      UFW_ASSERT(same_state(candidate.state, t.sites.back(), t.z_direction),
                 "Context {}: candidate {} does not have the state of the last site of its track.", ctx, i);
      UFW_ASSERT(candidate.particle == 211, "Context {}: candidate {} has the particle {}.", ctx, i,
                 candidate.particle);
      UFW_INFO("Context {}: track {} in slice {}, {} sites, {} hits, {} wires, chi2 {:.3f} ndf {:.3f}, q/p {:.6g}.",
               ctx, i, *track_slices.begin(), t.sites.size(), track_hits.size(), wires.size(), t.chi2, t.ndf,
               t.sites.front().state[tt::QOP]);
    }
    UFW_ASSERT(ctx < m_tracks.size() && tracks.size() == m_tracks[ctx], "Context {}: {} tracks, {} expected.", ctx,
               tracks.size(), ctx < m_tracks.size() ? m_tracks[ctx] : 0);
    UFW_INFO("Context {}: {} hits in {} slices, {} tracks checked.", ctx, hits.size(), slices.size(), tracks.size());
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::track_finder_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::track_finder_check)
