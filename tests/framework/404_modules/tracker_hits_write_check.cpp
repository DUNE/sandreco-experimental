#include <tracker/digi.h>
#include <tracker/hit.h>
#include <tracker/track.h>

#include "tracker_hits_dump.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman_engine/engine.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the store of tracker hits built by sand::tracker::tracker_hit_builder from the digits of
   * drift_fast_digi (404_tracker_hits_write.json), then makes tracks with keys into it and records hits and tracks in
   * a csv file for 405_tracker_hits_read.json, which reads them back from the root file.
   *
   * Checks on the hits of each context:
   * - one hit per digit, in digit order: hit i has digit() == i, the channel and the TDC of digit i;
   * - geometry, against the wire of the channel in sand::geoinfo: width equal to the maximum radius of the wire; the
   *   axis a unit vector along the wire, from head to tail; the centre at half the length from both ends.
   *   Bitwise equal where the value is copied, within a few rounding errors of the coordinates where it is computed;
   * - the crossing-time interval against the hand calculation with the calibration of this module's configuration
   *   (the same numbers as the engine's, checked too): earliest = TDC - (radius / v_d + length / v_w + t0), latest =
   *   TDC - t0, best = their midpoint; bit for bit, since the operations are those of the calculation.
   *
   * Tracks of each context with at least three hits (in sand::tracker::tracks, product "tracks"):
   * - a fitted-like track against the motion, one site per hit for the first six hits, both sides of each wire, with
   *   pseudo-random states, covariances, weights, residuals, radii and pulls, and two hypothesis summaries: its own
   *   (muon), in step with the track, and a proton fit;
   * - a track not fitted with three hits, one side each, and no summary;
   * - a failed track with two hits and a reason, and two summaries: its own failure (proton) and a pion fit.
   * Each track passes sand::tracker::track::validate().
   *
   * Configuration: `drift_velocity`, `wire_velocity` [mm/ns], `t0_offset` [ns]: the calibration of the engine;
   * `csv`: the file of the reference, relative to the basepath.
   */
  class tracker_hits_write_check : public ufw::process {
   public:
    tracker_hits_write_check()
      : process({{"digi", "sand::tracker::digits"}, {"hits", "sand::tracker::tracker_hits"}},
                {{"tracks", "sand::tracker::tracks"}}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_drift_velocity = cfg.at("drift_velocity");
      m_wire_velocity  = cfg.at("wire_velocity");
      m_t0_offset      = cfg.at("t0_offset");
      m_csv            = cfg.at("csv").get<std::string>();
    }

    void run() override;

   private:
    void check_hits(const sand::tracker::digits& digits, const sand::tracker::tracker_hits& hits);
    void make_tracks(const sand::tracker::tracker_hits& hits, sand::tracker::tracks& tracks) const;

    double m_drift_velocity{0.};
    double m_wire_velocity{0.};
    double m_t0_offset{0.};
    std::string m_csv;
  };

  namespace {

    /// Largest difference allowed between a coordinate computed from the wire ends and its exact value: a few
    /// rounding errors of the largest coordinate involved (each operation rounds by at most half an ulp)
    double rounding(double scale) { return 8. * std::numeric_limits<double>::epsilon() * scale; }

  } // namespace

  void tracker_hits_write_check::check_hits(const sand::tracker::digits& digits,
                                            const sand::tracker::tracker_hits& hits) {
    UFW_ASSERT(hits.size() == digits.size(), "There must be one hit per digit: {} hits, {} digits.", hits.size(),
               digits.size());
    auto const& tracker = instance<sand::geoinfo>().tracker();
    for (std::size_t i = 0; i < hits.size(); ++i) {
      auto const& h = hits.at(i);
      auto const& d = digits.at(i);
      UFW_ASSERT(h.digit() == i, "Hit {} must refer to digit {}, it refers to {}.", i, i, h.digit());
      UFW_ASSERT(h.channel() == d.channel(), "Hit {} must have the channel of its digit.", i);
      UFW_ASSERT(h.tdc() == d.tdc(), "Hit {} must have the TDC of its digit: {} and {}.", i, h.tdc(), d.tdc());

      auto const& w       = tracker.wire_at(d.channel());
      double const length = std::sqrt((w.tail - w.head).Mag2());
      double const scale  = std::max(std::sqrt(w.head.Mag2()), std::sqrt(w.tail.Mag2()));
      UFW_ASSERT(h.width() == w.max_radius, "Hit {} must have the maximum radius of its wire as width: {} and {}.", i,
                 h.width(), w.max_radius);
      // Axis: unit vector along the wire, from head to tail
      auto const along = (w.tail - w.head) / length;
      UFW_ASSERT(std::abs(h.axis().R() - 1.) <= rounding(1.), "The axis of hit {} must be a unit vector, |a| = {}.", i,
                 h.axis().R());
      UFW_ASSERT((h.axis() - along).R() <= rounding(1.), "The axis of hit {} must point from head to tail.", i);
      // Centre: at half the length from both ends
      double const to_head = std::sqrt((h.centre() - w.head).Mag2());
      double const to_tail = std::sqrt((h.centre() - w.tail).Mag2());
      UFW_ASSERT(std::abs(to_head - 0.5 * length) <= rounding(scale)
                     && std::abs(to_tail - 0.5 * length) <= rounding(scale),
                 "The centre of hit {} must be the midpoint of its wire: {} and {} mm from the ends, length {} mm.", i,
                 to_head, to_tail, length);
      // Crossing-time interval by hand, with the calibration of the configuration
      double const latest   = d.tdc() - m_t0_offset;
      double const earliest = d.tdc() - (w.max_radius / m_drift_velocity + length / m_wire_velocity + m_t0_offset);
      UFW_ASSERT(h.t().latest() == latest, "Hit {}: latest crossing time {}, expected {}.", i, h.t().latest(), latest);
      UFW_ASSERT(h.t().earliest() == earliest, "Hit {}: earliest crossing time {}, expected {}.", i,
                 h.t().earliest(), earliest);
      UFW_ASSERT(h.t().best() == 0.5 * (earliest + latest), "Hit {}: best crossing time {}, expected the midpoint {}.",
                 i, h.t().best(), 0.5 * (earliest + latest));
    }
  }

  void tracker_hits_write_check::make_tracks(const sand::tracker::tracker_hits& hits,
                                             sand::tracker::tracks& tracks) const {
    using track = sand::tracker::track;
    if (hits.size() < 3) {
      return;
    }
    std::mt19937 gen(4040 + ufw::context::current()->id());
    std::uniform_real_distribution<double> u(0., 1.);
    std::normal_distribution<double> g(0., 1.);

    // Fitted-like, against the motion, z decreasing along it: one site per hit, both sides
    track fitted;
    fitted.fit_hypothesis = 13;
    fitted.direction   = track::fit_direction::against_motion;
    fitted.z_direction = -1;
    fitted.status      = track::fit_status::ok;
    fitted.chi2        = 20. * u(gen);
    fitted.ndf         = 12. * u(gen);
    for (std::size_t i = 0; i < std::min<std::size_t>(6, hits.size()); ++i) {
      track::site s;
      s.z = hits.at(i).centre().z();
      for (auto& v : s.state) {
        v = g(gen);
      }
      for (auto& v : s.covariance) {
        v = u(gen);
      }
      for (auto side : {track::wire_side::left, track::wire_side::right}) {
        track::hit_on_track h;
        h.hit          = hits.key(i);
        h.side         = side;
        h.drift_radius = hits.at(i).max_radius() * u(gen);
        h.weight       = u(gen);
        h.residual     = g(gen);
        h.pull         = g(gen);
        s.hits.push_back(h);
      }
      fitted.sites.push_back(s);
    }
    std::sort(fitted.sites.begin(), fitted.sites.end(), [](const track::site& a, const track::site& b) {
      return a.z > b.z;
    });
    // Summaries: its own, in step with the track, and a proton fit
    track::hypothesis_fit own;
    own.hypothesis = fitted.fit_hypothesis;
    own.status     = fitted.status;
    own.chi2       = fitted.chi2;
    own.ndf        = fitted.ndf;
    own.qop        = fitted.sites.front().state[track::QOP];
    own.qop_sigma  = std::sqrt(fitted.sites.front().cov(track::QOP, track::QOP));
    track::hypothesis_fit proton;
    proton.hypothesis = 2212;
    proton.status     = track::fit_status::ok;
    proton.chi2       = 40. * u(gen);
    proton.ndf        = fitted.ndf;
    proton.qop        = g(gen);
    proton.qop_sigma  = u(gen);
    fitted.hypotheses = {own, proton};
    tracks.push_back(fitted);

    // Not fitted: three hits in shuffled order, one side each
    track finder;
    finder.fit_hypothesis = 211;
    std::vector<std::size_t> order(hits.size());
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), gen);
    for (std::size_t k = 0; k < 3; ++k) {
      track::site s;
      s.z = hits.at(order[k]).centre().z();
      track::hit_on_track h;
      h.hit  = hits.key(order[k]);
      h.side = k % 2 ? track::wire_side::right : track::wire_side::left;
      s.hits.push_back(h);
      finder.sites.push_back(s);
    }
    tracks.push_back(finder);

    // Failed: two hits and the reason of the failure
    track failed;
    failed.fit_hypothesis = 2212;
    failed.status = track::fit_status::propagation_failed;
    failed.reason = "pass 2: propagation to site 1 failed";
    for (std::size_t k = 0; k < 2; ++k) {
      track::site s;
      s.z = hits.at(hits.size() - 1 - k).centre().z();
      track::hit_on_track h;
      h.hit = hits.key(hits.size() - 1 - k);
      s.hits.push_back(h);
      failed.sites.push_back(s);
    }
    // Summaries: its own failure, and a pion fit that succeeded
    track::hypothesis_fit failed_own;
    failed_own.hypothesis = failed.fit_hypothesis;
    failed_own.status     = failed.status;
    failed_own.reason     = failed.reason;
    track::hypothesis_fit pion;
    pion.hypothesis   = 211;
    pion.status       = track::fit_status::ok;
    pion.chi2         = 5. * u(gen);
    pion.ndf          = 2. * u(gen);
    pion.qop          = g(gen);
    pion.qop_sigma    = u(gen);
    failed.hypotheses = {failed_own, pion};
    tracks.push_back(failed);

    for (auto const& t : tracks) {
      t.validate();
    }
  }

  void tracker_hits_write_check::run() {
    auto const ctx      = ufw::context::current()->id();
    auto const& digits  = get<sand::tracker::digits>("digi");
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto& tracks        = set<sand::tracker::tracks>("tracks");
    auto const& cal     = instance<sand::tracker::kalman::engine>().calibration();
    UFW_ASSERT(cal.drift.velocity == m_drift_velocity && cal.wire_velocity == m_wire_velocity
                   && cal.t0_offset == m_t0_offset,
               "The calibration of the engine must be the one of this check.");
    UFW_ASSERT(&hits == &sand::tracker::tracker_hits_store(), "The input 'hits' must be the store tracker_hits_store.");

    check_hits(digits, hits);
    make_tracks(hits, tracks);

    // Reference for the read run: one row per hit and per track
    auto const csv_file = ufw::config::expand_path(m_csv, ufw::config::io::write | ufw::config::io::file);
    std::ofstream csv(csv_file, ctx == 0 ? std::ios::trunc : std::ios::app);
    UFW_ASSERT(csv, "The csv file {} could not be opened for writing.", csv_file.string());
    for (std::size_t i = 0; i < hits.size(); ++i) {
      csv << "hit," << ctx << ',' << i << ',' << tracker_dump::dump(hits.at(i)) << '\n';
    }
    for (std::size_t j = 0; j < tracks.size(); ++j) {
      csv << "track," << ctx << ',' << j << ',' << tracker_dump::dump(tracks[j]) << '\n';
    }
    UFW_INFO("Context {}: {} digits, {} hits, {} tracks.", ctx, digits.size(), hits.size(), tracks.size());
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::tracker_hits_write_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::tracker_hits_write_check)
