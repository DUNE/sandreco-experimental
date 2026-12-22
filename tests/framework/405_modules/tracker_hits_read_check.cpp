#include <tracker/digi.h>
#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include "tracker_hits_dump.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/track_conversion.hpp>
#include <particle_table/particle_table.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cstddef>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace sand::test {

  /**
   * Reads back the digits, the store of tracker hits and the tracks written by 404_tracker_hits_write.json and checks
   * them against the csv recorded by the write run, bit for bit:
   * - every hit of the store, by position;
   * - every track, the keys of its hits and the hypothesis summaries included; the summaries pass
   *   sand::tracker::track::validate() and are found by their hypothesis;
   * - every key of every track resolves, through the store of the context, to the very element of the read-back
   *   store at its position;
   * - the digit of every hit is the read-back digit at hit.digit(), with the channel and the TDC of the hit.
   * Then the fitted track goes back to a Kalman track with the geometry and the particle table
   * (sand::tracker::kalman::to_kalman_track(), stored weights): the wires are those of sand::geoinfo for the channel
   * of each hit, the TDCs and sides those of the hits, the initial weights those of the track in the order of the fit
   * (against the motion: reversed). The same track with a negative fit hypothesis is rejected.
   *
   * The test fails if the csv has no hit or no track with hits, so that a lost branch cannot pass.
   *
   * Configuration: `csv`, the reference of the write run, relative to the basepath.
   */
  class tracker_hits_read_check : public ufw::process {
   public:
    tracker_hits_read_check()
      : process({{"digi", "sand::tracker::digits"},
                 {"hits", "sand::tracker::tracker_hits"},
                 {"tracks", "sand::tracker::tracks"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_csv = cfg.at("csv").get<std::string>();
    }

    void run() override;

   private:
    /// (kind, context, position) -> text form, as written by the write run
    using reference = std::map<std::tuple<std::string, std::size_t, std::size_t>, std::string>;
    const reference& load() const;

    std::string m_csv;
  };

  const tracker_hits_read_check::reference& tracker_hits_read_check::load() const {
    static const reference ref = [this] {
      reference r;
      auto const csv_file = ufw::config::expand_path(m_csv, ufw::config::io::read | ufw::config::io::file);
      std::ifstream in(csv_file);
      UFW_ASSERT(in, "The csv file {} written by the write run must be readable.", csv_file.string());
      std::string line;
      std::size_t n_hits = 0, n_track_hits = 0;
      while (std::getline(in, line)) {
        auto const a = line.find(',');
        auto const b = line.find(',', a + 1);
        auto const c = line.find(',', b + 1);
        UFW_ASSERT(c != std::string::npos, "Malformed csv line '{}'.", line);
        auto const kind = line.substr(0, a);
        auto const ctx  = std::stoull(line.substr(a + 1, b - a - 1));
        auto const pos  = std::stoull(line.substr(b + 1, c - b - 1));
        auto const text = line.substr(c + 1);
        UFW_ASSERT(r.emplace(std::make_tuple(kind, ctx, pos), text).second, "Duplicate csv row '{}'.", line);
        n_hits += kind == "hit";
        n_track_hits += kind == "track" && text.find(";h") != std::string::npos;
      }
      UFW_ASSERT(n_hits > 0, "The csv must contain at least one hit.");
      UFW_ASSERT(n_track_hits > 0, "The csv must contain at least one track with hits.");
      return r;
    }();
    return ref;
  }

  void tracker_hits_read_check::run() {
    using sand::tracker::kalman::refit_weights;
    auto const ctx = ufw::context::current()->id();
    auto const& ref = load();
    // The tracks first: the store is attached when a key is resolved (the late-attach path of 019)
    auto const& tracks = get<sand::tracker::tracks>("tracks");
    auto const& digits = get<sand::tracker::digits>("digi");
    auto const& hits   = get<sand::tracker::tracker_hits>("hits");

    // Every track and every key
    std::size_t n_tracks = 0;
    for (std::size_t j = 0; j < tracks.size(); ++j) {
      auto const& t = tracks[j];
      auto const it = ref.find(std::make_tuple(std::string("track"), ctx, j));
      UFW_ASSERT(it != ref.end(), "Track {} of context {} is not in the csv.", j, ctx);
      UFW_ASSERT(tracker_dump::dump(t) == it->second, "Track {} of context {} differs from the csv:\n{}\n{}", j, ctx,
                 tracker_dump::dump(t), it->second);
      // The rules of the hypothesis summaries hold after read-back, and each summary is found by its hypothesis
      t.validate();
      UFW_ASSERT(t.hypotheses.size() == (t.status == sand::tracker::track::fit_status::not_fitted ? 0u : 2u),
                 "Track {} of context {}: {} hypothesis summaries.", j, ctx, t.hypotheses.size());
      for (auto const& h : t.hypotheses) {
        UFW_ASSERT(t.find_hypothesis(h.hypothesis) == &h, "The summary of hypothesis {} must be found.", h.hypothesis);
      }
      for (auto const& s : t.sites) {
        for (auto const& h : s.hits) {
          UFW_ASSERT(static_cast<bool>(h.hit), "Key {} of track {} must be valid after read-back.", h.hit.get(), j);
          UFW_ASSERT(&*h.hit == &sand::tracker::tracker_hits_store().at(h.hit.get()),
                     "Key {} of track {} must resolve to that element of the store.", h.hit.get(), j);
          UFW_ASSERT(&*h.hit == &hits.at(h.hit.get()), "The store of the context must be the input 'hits'.");
        }
      }
      ++n_tracks;
    }
    // No track was lost
    UFW_ASSERT(ref.count(std::make_tuple(std::string("track"), ctx, tracks.size())) == 0,
               "Context {}: the csv has more than {} tracks.", ctx, tracks.size());

    // Every hit, and its digit
    for (std::size_t i = 0; i < hits.size(); ++i) {
      auto const& h = hits.at(i);
      auto const it = ref.find(std::make_tuple(std::string("hit"), ctx, i));
      UFW_ASSERT(it != ref.end(), "Hit {} of context {} is not in the csv.", i, ctx);
      UFW_ASSERT(tracker_dump::dump(h) == it->second, "Hit {} of context {} differs from the csv:\n{}\n{}", i, ctx,
                 tracker_dump::dump(h), it->second);
      UFW_ASSERT(h.digit() < digits.size(), "The digit {} of hit {} must be in the collection.", h.digit(), i);
      auto const& d = digits.at(h.digit());
      UFW_ASSERT(d.channel() == h.channel() && d.tdc() == h.tdc(),
                 "Hit {} must have the channel and the TDC of its digit.", i);
    }
    UFW_ASSERT(ref.count(std::make_tuple(std::string("hit"), ctx, hits.size())) == 0,
               "Context {}: the csv has more than {} hits.", ctx, hits.size());

    // The fitted track back to a Kalman track, with the geometry and the particle table
    auto const& tracker = instance<sand::geoinfo>().tracker();
    auto const& table   = instance<sand::particle_table>();
    for (auto const& t : tracks) {
      if (!t.fitted()) {
        continue;
      }
      auto const k = sand::tracker::kalman::to_kalman_track(t, hits, tracker, table, refit_weights::stored);
      UFW_ASSERT(k.hypothesis.mass == table.mass(t.fit_hypothesis),
                 "The hypothesis must be the one of the PDG code {}.", t.fit_hypothesis);
      auto const n    = t.sites.size();
      bool const back = t.direction == sand::tracker::track::fit_direction::against_motion;
      UFW_ASSERT(k.sites.size() == n && k.initial_weights.size() == n, "One Kalman site per site.");
      for (std::size_t s = 0; s < n; ++s) {
        auto const& in = t.sites[back ? n - 1 - s : s];
        auto const& ks = k.sites[s];
        UFW_ASSERT(ks.z == in.z && ks.candidates.size() == in.hits.size(), "Site {} must keep its z and hits.", s);
        for (std::size_t i = 0; i < in.hits.size(); ++i) {
          auto const& c  = ks.candidates[i];
          auto const& h  = *in.hits[i].hit;
          auto const& w  = tracker.wire_at(h.channel());
          auto const& hd = c.wire.head();
          auto const& tl = c.wire.tail();
          UFW_ASSERT(hd[0] == w.head.x() && hd[1] == w.head.y() && hd[2] == w.head.z() && tl[0] == w.tail.x()
                         && tl[1] == w.tail.y() && tl[2] == w.tail.z(),
                     "The wire of a candidate must be the wire of the channel of its hit.");
          UFW_ASSERT(c.tdc == h.tdc() && c.id == in.hits[i].hit.get()
                         && c.side == (in.hits[i].side == sand::tracker::track::wire_side::left ? +1 : -1),
                     "A candidate must have the TDC, the key and the side of its hit on track.");
          UFW_ASSERT(k.initial_weights[s][i] == in.hits[i].weight, "The initial weights must be those of the track.");
        }
      }
      // A stored hypothesis that is not positive is not converted
      auto bad           = t;
      bad.fit_hypothesis = -t.fit_hypothesis;
      bool rejected      = false;
      try {
        sand::tracker::kalman::to_kalman_track(bad, hits, tracker, table, refit_weights::stored);
      } catch (const std::invalid_argument&) {
        rejected = true;
      }
      UFW_ASSERT(rejected, "A negative fit hypothesis must be rejected by to_kalman_track().");
    }
    UFW_INFO("Context {}: {} hits, {} tracks read back and checked.", ctx, hits.size(), n_tracks);
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_hits_read_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_hits_read_check)
