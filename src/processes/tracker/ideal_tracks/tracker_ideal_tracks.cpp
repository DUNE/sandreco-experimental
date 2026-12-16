#include <tracker_ideal_tracks.hpp>

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/engine.hpp>
#include <kalman/hypothesis.hpp>
#include <kalman/track_conversion.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::tracker_ideal_tracks
   *
   * \brief Tracks of the true charged particles, with the hits assigned by the Monte Carlo truth (the "ideal pattern
   * recognition"), fitted with the Kalman engine.
   *
   * A validation module, not a reconstruction step: it reads the Monte Carlo truth, which does not exist on real data.
   * It is on the allow-list of sand_tracker_mc_truth (ALLOWED in tests/code_rules/check_mc_truth_boundary.py); no
   * reconstruction module may use its tracks or link it, since that would reach the truth through it, and the ctest
   * mc_truth_boundary would fail.
   *
   * The truth of the digits and of their particles comes from sand::tracker::mc_truth::make_event_truth(): each digit
   * belongs to the particle that set its TDC, the particle of its earliest signal (a digit with signals of several
   * particles is shared, and still belongs to that one only). For each charged particle that owns at least `min_hits`
   * digits the module makes one sand::tracker::track:
   *
   * - **Sites.** The digits of the particle ordered along its motion, by the true time of their deposit, grouped by
   *   wire plane: consecutive digits on the same plane are the candidates of one site, each digit with its two sides.
   *   The fit needs sites strictly monotonic in z: if the particle turns back in z (a loop, a backscatter), the track
   *   stops at the last site before the turn, and the digits after it are not on the track. The sites are stored
   *   along the motion, with `z_direction` the sign of the z steps (of the true p_z for a track of one site).
   * - **Direction.** Key `direction`: `"along"` the motion, `"against"` it, or `"truth_rule"`: against the motion if
   *   the true particle stops in the tracker (sand::tracker::mc_truth::particle_truth::stops_in_tracker(): it ends at
   *   rest, not in an inelastic interaction nor in a decay in flight, anywhere inside the tracker envelope, targets and
   *   frames included), along it otherwise. This is the rule of docs/kalman/usage.md, section "Engine and session",
   *   with the truth in place of a reconstructed test.
   * - **Seed.** On the first site of the fit order (the first along the motion for a fit along it, the last for a fit
   *   against it): the true state of the particle on that plane, from the deposit that set the TDC of the first digit
   *   of the site along the motion (sand::tracker::mc_truth::particle_truth::digit_states), smeared
   *   with independent Gaussian deviates of standard deviations `seed_smearing` (position for x and y, slope for tx and
   *   ty, qop_relative times |q/p| for q/p, time for t); its covariance is diagonal with the squares of the same
   *   standard deviations. The deviates come from the random engine of the framework, ufw::process::random_engine()
   *   (one std::mt19937_64 for the job, seeded once by the key "seed" of "contexts" and shared by the modules): six per
   *   track, drawn for every track, fitted or not, in the order of the tracks, so that the module gives the same
   *   tracks for the same digits and the same state of the engine. With sand::drift::drift_fast_digi, which orders the
   *   wires by DAQ channel, the whole job is reproducible bit for bit with a fixed seed (docs/kalman/validation.md,
   *   section "Fits of truth-assigned tracks").
   * - **Hypotheses.** Key `hypotheses`; an empty list (`[]`, the reference) means: fit with the hypothesis of the
   *   true particle, its PDG code without sign. Before issue 193 this was the meaning of the absent key; the key is
   *   now required. The track holds the full fit with the first hypothesis; the fits with the others, on the same
   *   sites with the same seed and direction, are its hypothesis summaries
   *   (sand::tracker::kalman::add_hypothesis_fit()).
   * - **Not fitted.** A track whose first hypothesis is an electron or a positron (the true particle's, with an empty
   *   `hypotheses`) is not fitted, since the Kalman library rejects them until issue 174: status not_fitted, reason
   *   s_electron_reason. A track without a true state on the seed site (its deposit is parallel to the wire plane,
   *   or the particle is at rest there) is not fitted either, with reason s_no_seed_reason. Both are counted in the
   *   log.
   *
   * The output has one track per particle that passes the cut, fitted or not, in increasing track id. The track ids
   * are those of the spill (sand::tracker::mc_truth). A track does not record its particle: the truth of its hits
   * gives it back.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are those
   * of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                         | Type     | Unit   | Range                            | Description               |
   * |------------------------------|----------|--------|----------------------------------|---------------------------|
   * | `min_hits`                   | `int`    | digits | >= 1                             | Least owned digits        |
   * | `seed_smearing.position`     | `double` | mm     | > 0                              | Smearing of x and y       |
   * | `seed_smearing.slope`        | `double` |        | > 0                              | Smearing of tx and ty     |
   * | `seed_smearing.qop_relative` | `double` |        | > 0                              | Smearing of q/p / \|q/p\| |
   * | `seed_smearing.time`         | `double` | ns     | > 0                              | Smearing of t             |
   * | `hypotheses`                 | `int[]`  |        | distinct PDG codes, not 11       | Fit hypotheses (*)        |
   * | `direction`                  | `string` |        | "along", "against", "truth_rule" | Direction of the fits     |
   *
   * (*) Empty (`[]`): the hypothesis of the true particle of each track, see note (4) below. Every number must be
   * finite.
   *
   * Reference values:
   *
   * | Name                         | Reference    | Justification                             |
   * |------------------------------|--------------|-------------------------------------------|
   * | `min_hits`                   | 10           | Hand-chosen, issue 180 (1)                |
   * | `seed_smearing.position`     | 1.0          | Hand-chosen, issue 180 (2)                |
   * | `seed_smearing.slope`        | 0.01         | Hand-chosen, issue 180 (2)                |
   * | `seed_smearing.qop_relative` | 0.1          | Hand-chosen, issue 180 (3)                |
   * | `seed_smearing.time`         | 2.0          | Hand-chosen, issue 180 (2)                |
   * | `hypotheses`                 | []           | The true particle (issue 180) (4)         |
   * | `direction`                  | "truth_rule" | The rule of the library, on the truth (5) |
   *
   * (1) Hand-chosen, issue 180: the value of the studies of the ideal tracks (docs/kalman/validation.md, section "Fits
   * of truth-assigned tracks"), equal to the cut of a reconstructable particle of the validation
   * (reconstructable.min_hits of tracker_validation).
   *
   * (2) Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections "Fit
   * direction" and "Fits of truth-assigned tracks").
   *
   * (3) Hand-chosen, issue 180: the smearing of the studies of the Kalman fit (docs/kalman/validation.md, sections "Fit
   * direction" and "Fits of truth-assigned tracks"), 10% of \|q/p\|.
   *
   * (4) Empty: fit with the hypothesis of the true particle, its PDG code without sign (issue 180): the ideal tracks
   * measure the fit, not the particle identification. Before issue 193 this was the meaning of the absent key; the key
   * is now required, and [] asks for the true particle.
   *
   * (5) The rule of docs/kalman/usage.md, section "Engine and session", with the truth in place of a reconstructed
   * test: against the motion if the true particle stops in the tracker, along it otherwise.
   *
   * The configured hypotheses must be charged particles of the particle table
   * (sand::tracker::kalman::hypothesis_from_pdg(), checked at the first event); electrons and positrons are rejected at
   * configuration.
   *
   * \subsection Dependencies
   * | Type                            | Comment                                                                  |
   * |---------------------------------|--------------------------------------------------------------------------|
   * | `sand::edep_reader`             | Truth of the event, a local of "contexts"                                |
   * | `sand::geoinfo`                 | Wires of the tracker                                                     |
   * | `sand::root_tgeomanager`        | Volume of the end of each particle (does it stop in the tracker?)        |
   * | `sand::particle_table`          | Charges of the true particles and the mass hypotheses                    |
   * | `sand::tracker::kalman::engine` | Field, material, calibration and fit settings; configured in "globals"   |
   *
   * \subsection Requirements
   * | Name   | Type                          | Comment                                                         |
   * |--------|-------------------------------|-----------------------------------------------------------------|
   * | `digi` | `sand::tracker::digits`       | Digits of the tracker, with their truth                         |
   * | `hits` | `sand::tracker::tracker_hits` | The store `tracker_hits_store`, made from these digits by sand::tracker::tracker_hit_builder |
   *
   * \subsection Products
   * | Name     | Type                    | Comment                                                     |
   * |----------|-------------------------|-------------------------------------------------------------|
   * | `tracks` | `sand::tracker::tracks` | One track per true charged particle with at least `min_hits` digits |
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::tracker_ideal_tracks" : {
   *     "min_hits" : 10,
   *     "seed_smearing" : { "position" : 1.0, "slope" : 0.01, "qop_relative" : 0.1, "time" : 2.0 },
   *     "hypotheses" : [],
   *     "direction" : "truth_rule"
   *   },
   *   "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store" },
   *   "prods" : { "tracks" : "ideal_tracks" }
   * }
   * \endcode
   */
  tracker_ideal_tracks::tracker_ideal_tracks()
    : process({{"digi", "sand::tracker::digits"}, {"hits", "sand::tracker::tracker_hits"}},
              {{"tracks", "sand::tracker::tracks"}}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::tracker_ideal_tracks";

    /// The value at the dotted path of cfg (e.g. "seed_smearing.time"); the group on the way must be an object.
    const ufw::json& required(const ufw::json& cfg, std::string_view path) {
      auto const dot = path.find('.');
      if (!cfg.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: the configuration must be an object of keys, got {}.", s_name, cfg.dump()));
      }
      std::string const head(path.substr(0, dot));
      if (!cfg.contains(head)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, path));
      }
      if (dot == std::string_view::npos) {
        return cfg.at(head);
      }
      auto const& group = cfg.at(head);
      if (!group.is_object()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be an object of keys, got {}.", s_name, head, group.dump()));
      }
      std::string const key(path.substr(dot + 1));
      if (!group.contains(key)) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: missing required key '{}'.", s_name, path));
      }
      return group.at(key);
    }

    /// The number at path; its range is checked once all the keys are read.
    double number(const ufw::json& cfg, std::string_view path) {
      auto const& v = required(cfg, path);
      if (!v.is_number()) {
        UFW_EXCEPT(std::invalid_argument, fmt::format("{}: '{}' must be a number, got {}.", s_name, path, v.dump()));
      }
      return v.get<double>();
    }

  } // namespace

  void tracker_ideal_tracks::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read, the ranges once
    // all the keys are read, so that a key left out of the reading fails them with its value not set
    auto const& mh = required(cfg, "min_hits");
    // Non-negative, so that the conversion keeps the value
    if (!mh.is_number_integer() || mh.get<long long>() < 0) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'min_hits' must be a non-negative integer, got {}.", s_name, mh.dump()));
    }
    m_min_hits = mh.get<std::size_t>();

    m_sigma_position     = number(cfg, "seed_smearing.position");
    m_sigma_slope        = number(cfg, "seed_smearing.slope");
    m_sigma_qop_relative = number(cfg, "seed_smearing.qop_relative");
    m_sigma_time         = number(cfg, "seed_smearing.time");

    // An empty list: the hypothesis of the true particle of each track
    m_hypotheses.clear();
    auto const& h = required(cfg, "hypotheses");
    if (!h.is_array()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'hypotheses' must be an array of PDG codes (empty: the true particle's), got {}.",
                             s_name, h.dump()));
    }
    for (auto const& x : h) {
      if (!x.is_number_integer() || x.get<long long>() < std::numeric_limits<int>::min()
          || x.get<long long>() > std::numeric_limits<int>::max()) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'hypotheses' must hold integer PDG codes, got {}.", s_name, x.dump()));
      }
      m_hypotheses.push_back(x.get<int>());
    }

    auto const& d = required(cfg, "direction");
    if (d == "along") {
      m_direction = direction_rule::along;
    } else if (d == "against") {
      m_direction = direction_rule::against;
    } else if (d == "truth_rule") {
      m_direction = direction_rule::truth_rule;
    } else {
      UFW_EXCEPT(
          std::invalid_argument,
          fmt::format("{}: 'direction' must be \"along\", \"against\" or \"truth_rule\", got {}.", s_name, d.dump()));
    }

    // The ranges and the consistency of the hypotheses: NaN, 0 and s_unset_direction (not set) fail them
    if (m_min_hits < 1) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("{}: 'min_hits' must be an integer of at least 1, got {}.", s_name, m_min_hits));
    }
    for (auto const& [key, v] :
         {std::pair{"seed_smearing.position", m_sigma_position}, std::pair{"seed_smearing.slope", m_sigma_slope},
          std::pair{"seed_smearing.qop_relative", m_sigma_qop_relative},
          std::pair{"seed_smearing.time", m_sigma_time}}) {
      if (!std::isfinite(v) || !(v > 0.)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be a positive finite number, got {}.", s_name, key, v));
      }
    }
    // Stored as positive codes (m_hypotheses)
    for (auto& code : m_hypotheses) {
      if (code == 0) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'hypotheses' must hold non-zero integer PDG codes, got 0.", s_name));
      }
      code = std::abs(code);
      if (code == 11) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'hypotheses' holds {}: electron and positron hypotheses are not supported until "
                               "the electron energy-loss model exists (issue 174).",
                               s_name, code));
      }
    }
    for (std::size_t i = 0; i < m_hypotheses.size(); ++i) {
      if (std::find(m_hypotheses.begin(), m_hypotheses.begin() + i, m_hypotheses[i]) != m_hypotheses.begin() + i) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'hypotheses' holds the hypothesis {} more than once.", s_name, m_hypotheses[i]));
      }
    }
    if (m_direction != direction_rule::along && m_direction != direction_rule::against
        && m_direction != direction_rule::truth_rule) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("{}: 'direction' is not set.", s_name));
    }
  }

  /// \brief Makes and fits the track of each true charged particle with at least min_hits digits.
  void tracker_ideal_tracks::run() {
    namespace kf       = sand::tracker::kalman;
    auto const& digits = get<sand::tracker::digits>("digi");
    auto const& hits   = get<sand::tracker::tracker_hits>("hits");
    auto& out          = set<sand::tracker::tracks>("tracks");
    UFW_ASSERT(&hits == &sand::tracker::tracker_hits_store(),
               "The requirement 'hits' of {} must have the public id tracker_hits_store, the id of the store of "
               "tracker hits.",
               s_name);
    if (hits.size() != digits.size()) {
      UFW_ERROR("{}: the store of tracker hits has {} hits and the digits are {}: the hits must be made from these "
                "digits, one per digit (sand::tracker::tracker_hit_builder).",
                s_name, hits.size(), digits.size());
    }

    auto const& table = instance<sand::particle_table>();
    if (!m_kf) {
      m_kf = instance<kf::engine>().make_session();
      for (int code : m_hypotheses) {
        kf::hypothesis_from_pdg(table, code); // throws for a code that is not a charged particle of the table
      }
    }
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    auto const truth    = mc_truth::make_event_truth(instance<sand::edep_reader>(), digits, geo,
                                                     *instance<sand::root_tgeomanager>().navigator(), table);

    std::normal_distribution<double> gauss(0., 1.);
    std::size_t const before_tracks = m_tracks;
    for (auto const& p : truth.particles) {
      if (p.digits.size() < m_min_hits) {
        continue;
      }
      std::array<double, kf::s_dim> dev{};
      for (auto& d : dev) {
        d = gauss(random_engine());
      }

      // Sites along the motion: consecutive digits on the same plane, until the particle turns back in z
      struct site_digits {
        double z;                        // plane
        std::size_t first;               // position in p.digits of its first digit along the motion
        std::vector<std::size_t> digits; // positions in the digit collection
      };
      std::vector<site_digits> sites;
      int z_direction = 0;
      for (std::size_t k = 0; k < p.digits.size(); ++k) {
        std::size_t const i = p.digits[k];
        double const z      = kf::to_wire_geometry(tracker.wire_at(hits[i].channel())).z();
        if (!sites.empty() && std::abs(z - sites.back().z) <= mc_truth::s_plane_tolerance) {
          sites.back().digits.push_back(i);
          continue;
        }
        if (!sites.empty()) {
          int const step = z > sites.back().z ? +1 : -1;
          if (z_direction == 0) {
            z_direction = step;
          } else if (step != z_direction) {
            ++m_truncated;
            UFW_DEBUG("{}: particle {} turns back in z at z = {} mm; its track stops at the site before.", s_name,
                      p.track_id, z);
            break;
          }
        }
        sites.push_back({z, k, {i}});
      }
      if (z_direction == 0) {
        auto const& state = p.digit_states[sites.front().first];
        z_direction       = state ? state->direction : +1;
      }

      bool const stops     = p.stops_in_tracker();
      auto const direction = m_direction == direction_rule::along   ? kf::fit_direction::along_motion
                           : m_direction == direction_rule::against ? kf::fit_direction::against_motion
                           : stops                                  ? kf::fit_direction::against_motion
                                                                    : kf::fit_direction::along_motion;
      if (direction == kf::fit_direction::against_motion) {
        std::reverse(sites.begin(), sites.end());
        ++m_against;
      }

      kf::track trk;
      for (auto const& s : sites) {
        kf::site ks{s.z, {}};
        for (std::size_t i : s.digits) {
          auto const w = kf::to_wire_geometry(tracker.wire_at(hits[i].channel()));
          ks.candidates.push_back({w, hits[i].tdc(), +1, i});
          ks.candidates.push_back({w, hits[i].tdc(), -1, i});
        }
        trk.sites.push_back(std::move(ks));
      }

      int const code = m_hypotheses.empty() ? std::abs(p.pdg) : m_hypotheses.front();
      ++m_tracks;
      if (code == 11) {
        auto t   = kf::to_tracker_track(trk, code, z_direction, direction, hits);
        t.reason = s_electron_reason;
        out.push_back(std::move(t));
        ++m_electrons;
        continue;
      }
      trk.hypothesis = kf::hypothesis_from_pdg(table, code);

      auto const& first    = sites.front(); // the first site of the fit order
      auto const& crossing = p.digit_states[first.first];
      if (!crossing) {
        auto t   = kf::to_tracker_track(trk, code, z_direction, direction, hits);
        t.reason = s_no_seed_reason;
        out.push_back(std::move(t));
        ++m_no_seed;
        continue;
      }
      double const sigma[kf::s_dim] = {m_sigma_position,
                                       m_sigma_position,
                                       m_sigma_slope,
                                       m_sigma_slope,
                                       m_sigma_qop_relative * std::abs(crossing->qop),
                                       m_sigma_time};
      kf::state seed;
      seed.z            = first.z;
      seed.direction    = z_direction;
      seed.par[kf::X]   = crossing->x;
      seed.par[kf::Y]   = crossing->y;
      seed.par[kf::TX]  = crossing->tx;
      seed.par[kf::TY]  = crossing->ty;
      seed.par[kf::QOP] = crossing->qop;
      seed.par[kf::T]   = crossing->t;
      for (unsigned int k = 0; k < kf::s_dim; ++k) {
        seed.par[k] += sigma[k] * dev[k];
        seed.cov(k, k) = sigma[k] * sigma[k];
      }

      auto const outcome = m_kf.fit(trk, seed, direction);
      auto t             = kf::to_tracker_track(trk, outcome, code, z_direction, direction, hits, m_kf.calibration());
      if (outcome.ok()) {
        ++m_fitted;
      } else {
        ++m_failed;
        UFW_DEBUG("{}: the fit of particle {} (PDG {}, {} sites, {} the motion, true |p| {} MeV on the seed site, "
                  "stops in the tracker: {}) failed: {}",
                  s_name, p.track_id, p.pdg, sites.size(),
                  direction == kf::fit_direction::along_motion ? "along" : "against", crossing->p, stops,
                  outcome.reason);
      }
      for (std::size_t h = 1; h < m_hypotheses.size(); ++h) {
        kf::track other{kf::hypothesis_from_pdg(table, m_hypotheses[h]), trk.sites, {}};
        auto const other_outcome = m_kf.fit(other, seed, direction);
        kf::add_hypothesis_fit(t, other, other_outcome, m_hypotheses[h]);
      }
      out.push_back(std::move(t));
    }
    UFW_INFO("{}: {} tracks in this event; in the job {} tracks: {} fitted, {} failed, {} electrons or positrons and "
             "{} without a seed not fitted, {} cut where the particle turns back, {} fitted against the motion.",
             s_name, m_tracks - before_tracks, m_tracks, m_fitted, m_failed, m_electrons, m_no_seed, m_truncated,
             m_against);
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::tracker_ideal_tracks)
