#include <tracker/digi.h>
#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include "tracker_hits_dump.hpp"

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <tracker_calibration/tracker_calibration.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <random>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the store of tracker hits built by sand::tracker::hit_builder from the digits of
   * drift_fast_digi (504_tracker_hits_write.json), then makes tracks with keys into it and records hits and tracks in
   * a csv file for 505_tracker_hits_read.json, which reads them back from the root file.
   *
   * Checks on the hits of each context:
   * - one hit per digit, in digit order: hit i has digit() == i, the channel and the TDC of digit i;
   * - the crossing-time interval against the hand calculation with the calibration of this module's configuration
   *   (the same numbers as the calibration of the job, checked too) and the wire of the channel in sand::geoinfo:
   *   earliest = TDC - (radius / v_d + length / v_w + t0), latest = TDC - t0, best = their midpoint; bit for bit, since
   *   the operations are those of the calculation.
   *
   * Tracks of each context with at least three hits (in sand::tracker::tracks, product "tracks"), of pseudo-random
   * numbers:
   * - a track downstream with the first hits, on both sides of the wires, and three fits that succeeded;
   * - a track upstream whose fit as a proton failed, with a reason, and with a hit of weight 0.
   *
   * Configuration: `drift_velocity`, `wire_velocity` [mm/ns], `t0` [ns]: the calibration of the job;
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
      m_t0             = cfg.at("t0");
      m_csv            = cfg.at("csv").get<std::string>();
    }

    void run() override;

   private:
    void check_hits(const sand::tracker::digits& digits, const sand::tracker::tracker_hits& hits);
    void make_tracks(const sand::tracker::tracker_hits& hits, const sand::geoinfo::tracker_info& tracker,
                     sand::tracker::tracks& tracks) const;

    double m_drift_velocity{0.};
    double m_wire_velocity{0.};
    double m_t0{0.};
    std::string m_csv;
  };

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
      // Crossing-time interval by hand, with the calibration of the configuration
      double const latest   = d.tdc() - m_t0;
      double const earliest = d.tdc() - (w.max_radius / m_drift_velocity + length / m_wire_velocity + m_t0);
      auto const& t         = h.crossing_interval();
      UFW_ASSERT(t.latest() == latest, "Hit {}: latest crossing time {}, expected {}.", i, t.latest(), latest);
      UFW_ASSERT(t.earliest() == earliest, "Hit {}: earliest crossing time {}, expected {}.", i, t.earliest(),
                 earliest);
      UFW_ASSERT(t.best() == 0.5 * (earliest + latest), "Hit {}: best crossing time {}, expected the midpoint {}.", i,
                 t.best(), 0.5 * (earliest + latest));
    }
  }

  namespace {

    using sand::tracker::state;
    using sand::tracker::track;
    using sand::tracker::track_fit;
    using sand::tracker::wire_side;

    state random_state(double z, sand::tracker::z_direction motion, std::mt19937& generator) {
      std::normal_distribution<double> gauss(0., 1.);
      state s;
      s.z      = z;
      s.motion = motion;
      for (unsigned int i = 0; i < state::s_dim; ++i) {
        s.par[i] = gauss(generator);
        for (unsigned int j = 0; j <= i; ++j) {
          s.cov(i, j) = gauss(generator);
        }
      }
      return s;
    }

  } // namespace

  void tracker_hits_write_check::make_tracks(const sand::tracker::tracker_hits& hits,
                                             const sand::geoinfo::tracker_info& tracker,
                                             sand::tracker::tracks& tracks) const {
    if (hits.size() < 3) {
      return;
    }
    std::mt19937 generator(4040 + ufw::context::current()->id());
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (auto const motion : {sand::tracker::z_direction::downstream, sand::tracker::z_direction::upstream}) {
      bool const upstream = motion == sand::tracker::z_direction::upstream;
      track t;
      t.slice = upstream ? 1 : 0;
      // The z of a hit is that of the midpoint of its wire
      std::vector<double> planes;
      for (std::size_t i = 0; i < std::min<std::size_t>(6, hits.size()); ++i) {
        auto const& wire = tracker.wire_at(hits.at(i).channel());
        planes.push_back(0.5 * (wire.head.z() + wire.tail.z()));
        t.hits.push_back({hits.key(i), i % 2 == 0 ? wire_side::left : wire_side::right, uniform(generator)});
      }
      for (int const particle : {13, 211, 2212}) {
        track_fit fit;
        fit.particle = particle;
        if (upstream && particle == 2212) {
          fit.failure = "propagation to z = 1234.5 mm";
        } else {
          fit.chi2 = 20. * uniform(generator);
          fit.ndf  = 12. * uniform(generator);
          for (double const z : planes) {
            fit.states.push_back(random_state(z, motion, generator));
          }
        }
        t.fits.push_back(fit);
      }
      if (upstream) {
        t.hits.back().weight = 0.;
      }
      tracks.push_back(t);
    }
  }

  void tracker_hits_write_check::run() {
    auto const ctx      = ufw::context::current()->id();
    auto const& digits  = get<sand::tracker::digits>("digi");
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto& tracks        = set<sand::tracker::tracks>("tracks");
    auto const& tracker = instance<sand::geoinfo>().tracker();
    auto const& cal     = instance<sand::tracker::tracker_calibration>().at(tracker.wire_at(digits.at(0).channel()));
    UFW_ASSERT(cal.drift_velocity == m_drift_velocity && cal.wire_velocity == m_wire_velocity && cal.t0 == m_t0,
               "The calibration of the job must be the one of this check.");
    UFW_ASSERT(&hits == &sand::tracker::tracker_hits_store(), "The input 'hits' must be the store tracker_hits_store.");

    check_hits(digits, hits);
    make_tracks(hits, instance<sand::geoinfo>().tracker(), tracks);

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
