#include "finding.hpp"

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace sand::tracker::finding {

  namespace kf = sand::tracker::kalman;
  namespace su = sand::utils;

  std::optional<std::string> check(const finder_config& cfg) {
    // min_wires: at least one degree of freedom, 6 parameters + 1; s_unset_count (0) fails. The DAF weights are in
    // [0, 1]: a threshold of 1 or more would assign no hit
    return su::first({su::number("used_weight", cfg.used_weight, 0., true, 1., false),
                      su::integer("min_wires", cfg.min_wires, static_cast<std::size_t>(kf::s_min_measurements)),
                      su::number("max_chi2_ndf", cfg.max_chi2_ndf, 0., false),
                      su::number("max_used_fraction", cfg.max_used_fraction, 0., true, 1.),
                      su::integer("max_iterations", cfg.max_iterations, 1)});
  }

  std::optional<std::size_t> window_hits::find(std::size_t store_position) const {
    auto const it = m_by_store.find(store_position);
    if (it == m_by_store.end()) {
      return std::nullopt;
    }
    return it->second;
  }

  void window_hits::add(const sand::tracker::kalman::located_hit& h) {
    if (!m_by_store.emplace(h.hit, hits.size()).second) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::finding::window_hits: the hit {} is in the window twice.", h.hit));
    }
    hits.push_back(h);
  }

  namespace {

    /// The order in which the seeds of a window are tried, the best first (see find_tracks()): positions in seeds
    std::vector<std::size_t> order_seeds(const std::vector<seed>& seeds) {
      // chi2 / ndf, +infinity when it is not a number or ndf < 1
      std::vector<double> quality(seeds.size());
      for (std::size_t i = 0; i < seeds.size(); ++i) {
        double const q = seeds[i].ndf >= 1 ? seeds[i].chi2 / seeds[i].ndf : std::numeric_limits<double>::quiet_NaN();
        quality[i]     = std::isnan(q) ? std::numeric_limits<double>::infinity() : q;
      }
      std::vector<std::size_t> order(seeds.size());
      std::iota(order.begin(), order.end(), std::size_t{0});
      std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (quality[a] != quality[b]) {
          return quality[a] < quality[b];
        }
        if (seeds[a].ndf != seeds[b].ndf) {
          return seeds[a].ndf > seeds[b].ndf;
        }
        auto const& ha  = seeds[a].hits;
        auto const& hb  = seeds[b].hits;
        auto const less = std::lexicographical_compare(
            ha.begin(), ha.end(), hb.begin(), hb.end(),
            [](const tracker_hits_index& x, const tracker_hits_index& y) { return x.get() < y.get(); });
        auto const more = std::lexicographical_compare(
            hb.begin(), hb.end(), ha.begin(), ha.end(),
            [](const tracker_hits_index& x, const tracker_hits_index& y) { return x.get() < y.get(); });
        if (less != more) {
          return less;
        }
        return a < b;
      });
      return order;
    }

    /// Fraction of the hits of a seed already used by accepted tracks (flag of each hit of the window); 0 for a seed
    /// without hits
    double used_fraction(const seed& s, const window_hits& hits, const std::vector<bool>& used) {
      if (s.hits.empty()) {
        return 0.;
      }
      std::size_t n = 0;
      for (auto const& key : s.hits) {
        auto const k = hits.find(key.get());
        if (!k) {
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("sand::tracker::finding::used_fraction: the hit {} of the seed is not in its window.",
                                 key.get()));
        }
        n += used[*k] ? 1 : 0;
      }
      return static_cast<double>(n) / static_cast<double>(s.hits.size());
    }

    /// The hits assigned to a fitted track: those whose weight, the sum of the DAF weights of their candidates, is
    /// above used_weight (see find_tracks()). Store positions of the hits, increasing.
    std::vector<std::size_t> assigned_hits(const kf::track& trk, double used_weight) {
      auto const& w = trk.fit.weights;
      if (w.size() != trk.sites.size()) {
        UFW_EXCEPT(
            std::invalid_argument,
            fmt::format("sand::tracker::finding::assigned_hits: the fit has {} sites of weights, the track {} sites.",
                        w.size(), trk.sites.size()));
      }
      std::map<std::size_t, double> weight; // store position -> sum of the weights of its candidates
      for (std::size_t k = 0; k < trk.sites.size(); ++k) {
        auto const& cands = trk.sites[k].candidates;
        if (w[k].size() != cands.size()) {
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("sand::tracker::finding::assigned_hits: site {} has {} candidates and {} weights.", k,
                                 cands.size(), w[k].size()));
        }
        for (std::size_t i = 0; i < cands.size(); ++i) {
          weight[cands[i].id] += w[k][i];
        }
      }
      std::vector<std::size_t> out;
      for (auto const& [id, sum] : weight) {
        if (sum > used_weight) {
          out.push_back(id);
        }
      }
      return out;
    }

    /// Number of distinct wires of a set of hits of the window, given by their store positions
    std::size_t distinct_wires(const window_hits& hits, const std::vector<std::size_t>& positions) {
      std::set<std::size_t> wires;
      for (auto p : positions) {
        auto const k = hits.find(p);
        if (!k) {
          UFW_EXCEPT(std::invalid_argument,
                     fmt::format("sand::tracker::finding::distinct_wires: the hit {} is not in the window.", p));
        }
        wires.insert(hits.hits[*k].place.wire_index);
      }
      return wires.size();
    }

    /// Why a candidate was not accepted (or that it was)
    enum class verdict {
      accepted,   ///< Accepted
      fit_failed, ///< The DAF outcome of the refit is not ok
      few_wires,  ///< Fewer than min_wires wires with a hit of weight above used_weight
      bad_chi2,   ///< chi2 / ndf above max_chi2_ndf, or ndf not positive
    };

    /// Acceptance of a refitted candidate: the outcome is ok, at least min_wires distinct wires are assigned, and
    /// chi2 / ndf of the fit is at most max_chi2_ndf (with ndf > 0)
    verdict judge(const candidate& c, const window_hits& hits, const finder_config& cfg) {
      if (!c.outcome.ok()) {
        return verdict::fit_failed;
      }
      if (distinct_wires(hits, assigned_hits(c.track, cfg.used_weight)) < cfg.min_wires) {
        return verdict::few_wires;
      }
      double const ndf = c.track.fit.ndf;
      if (!(ndf > 0.) || !(c.track.fit.chi2 / ndf <= cfg.max_chi2_ndf)) {
        return verdict::bad_chi2;
      }
      return verdict::accepted;
    }

    /// The candidate reduced to its assigned hits and fitted again, from the weights of the first fit on the kept
    /// candidates; nothing if fewer than 7 sites are left
    std::optional<candidate> prune_and_refit(const candidate& c, double used_weight, kf::session& kfs) {
      auto const keep_list = assigned_hits(c.track, used_weight);
      std::set<std::size_t> const keep(keep_list.begin(), keep_list.end());
      candidate out;
      out.prior            = c.prior;
      out.direction        = c.direction;
      out.track.hypothesis = c.track.hypothesis;
      auto const& weights  = c.track.fit.weights;
      for (std::size_t k = 0; k < c.track.sites.size(); ++k) {
        kf::site s{c.track.sites[k].z, {}};
        std::vector<double> w;
        for (std::size_t i = 0; i < c.track.sites[k].candidates.size(); ++i) {
          auto const& cand = c.track.sites[k].candidates[i];
          if (keep.count(cand.id) != 0) {
            s.candidates.push_back(cand);
            w.push_back(weights[k][i]);
          }
        }
        if (!s.candidates.empty()) {
          out.track.sites.push_back(std::move(s));
          out.track.initial_weights.push_back(std::move(w));
        }
      }
      // 6 parameters: at least 7 sites for one degree of freedom
      if (out.track.sites.size() < kf::s_min_measurements) {
        return std::nullopt;
      }
      out.outcome = kfs.fit(out.track, out.prior, out.direction);
      return out;
    }

  } // namespace

  std::vector<accepted_track> find_tracks(const std::vector<seed>& seeds, const window_hits& hits,
                                          const algorithm_step& step, const reseeder& reseed, kf::session& kfs,
                                          const finder_config& cfg, finder_counters& counters) {
    std::vector<accepted_track> out;
    std::vector<bool> used(hits.hits.size(), false);
    std::vector<seed> current = seeds;
    for (int it = 0; it < cfg.max_iterations; ++it) {
      if (it > 0) {
        std::vector<std::size_t> free;
        for (std::size_t k = 0; k < hits.hits.size(); ++k) {
          if (!used[k]) {
            free.push_back(hits.hits[k].hit);
          }
        }
        current = reseed(free);
      }
      // Totals per iteration, over the windows
      if (counters.accepted.size() <= static_cast<std::size_t>(it)) {
        counters.accepted.resize(it + 1, 0);
        counters.new_seeds.resize(it + 1, 0);
      }
      counters.new_seeds[it] += current.size();
      std::size_t accepted = 0;
      for (auto i : order_seeds(current)) {
        auto const& s = current[i];
        ++counters.seeds;
        if (used_fraction(s, hits, used) > cfg.max_used_fraction) {
          ++counters.skipped_used;
          continue;
        }
        std::vector<bool> available(hits.hits.size(), true);
        if (!cfg.allow_shared_hits) {
          for (std::size_t k = 0; k < used.size(); ++k) {
            available[k] = !used[k];
          }
        }
        auto c = step(s, hits, available, kfs);
        if (!c) {
          ++counters.no_candidate;
          continue;
        }
        if (!c->outcome.ok()) {
          ++counters.fit_failed;
          UFW_DEBUG("sand::tracker::finding::find_tracks: iteration {}, seed {} ({} sites): the fit failed: {}", it, i,
                    c->track.sites.size(), c->outcome.reason);
          continue;
        }
        auto refit = prune_and_refit(*c, cfg.used_weight, kfs);
        if (!refit) {
          ++counters.few_wires;
          continue;
        }
        switch (judge(*refit, hits, cfg)) {
        case verdict::fit_failed:
          ++counters.fit_failed;
          UFW_DEBUG("sand::tracker::finding::find_tracks: iteration {}, seed {} ({} sites): the refit failed: {}", it,
                    i, refit->track.sites.size(), refit->outcome.reason);
          continue;
        case verdict::few_wires:
          ++counters.few_wires;
          continue;
        case verdict::bad_chi2:
          ++counters.bad_chi2;
          continue;
        case verdict::accepted:
          break;
        }
        UFW_DEBUG(
            "sand::tracker::finding::find_tracks: iteration {}, seed {} at z {}: accepted with {} sites from z {} "
            "to {}",
            it, i, s.z, refit->track.sites.size(), refit->track.sites.front().z, refit->track.sites.back().z);
        // Every hit of the output track is used: its sites hold the assigned hits of the first fit only
        for (auto const& site : refit->track.sites) {
          for (auto const& cand : site.candidates) {
            auto const k = hits.find(cand.id);
            UFW_ASSERT(k.has_value(),
                       "sand::tracker::finding::find_tracks: the algorithm step returned the hit {}, "
                       "which is not in the window.",
                       cand.id);
            used[*k] = true;
          }
        }
        out.push_back(accepted_track{std::move(*refit), static_cast<std::size_t>(it)});
        ++accepted;
      }
      counters.accepted[it] += accepted;
      if (accepted == 0) {
        break;
      }
    }
    return out;
  }

} // namespace sand::tracker::finding
