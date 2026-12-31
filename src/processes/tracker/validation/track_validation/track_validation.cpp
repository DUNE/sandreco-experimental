#include <track_validation.hpp>
#include <track_validation_internal.hpp>
#include <energy_loss.hpp>

#include <edep_reader/edep_reader.hpp>
#include <genie_reader/genie_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <particle_table/particle.hpp>
#include <tracker_kalman/expected_measurement.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>
#include <validation/comparison.hpp>
#include <validation/statistics.hpp>
#include <validation/truth_comparison.hpp>

#include <TDirectory.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TGeoNavigator.h>
#include <TGeoNode.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TTree.h>

#include <common/utils/settings_reader.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace sand::tracker {

  /**
   * \class sand::tracker::track_validation
   *
   * \brief Validation of a collection of tracks against the Monte Carlo truth, into a ROOT file and a JSON summary.
   *
   * It associates the tracks with the true particles and measures the efficiency, purity, clones and fakes, one fit of
   * each track at its start, the fits as each particle and the electrons. It writes a ROOT file with histograms and two
   * ntuples, and a JSON summary of the main numbers.
   *
   * A validation module, not a reconstruction step: it reads the Monte Carlo truth, which does not exist on real data.
   * It is on the allow-list of sand_tracker_mc_truth (ALLOWED in tests/code_rules/check_mc_truth_boundary.py). The
   * input is any sand::tracker::tracks collection, chosen with the requirement `tracks`: the tracks of
   * sand::tracker::track_fitter, from the candidates of sand::tracker::track_finder or from those of
   * sand::tracker::ideal_candidates. The definitions of every metric are in docs/tracker/validation.md; in brief:
   *
   * - **Truth.** sand::tracker::mc_truth::make_event_truth() on the digits: each digit belongs to its owner, the
   *   particle that set its TDC, even if other particles contributed to it.
   * - **Association.** Each track goes to the particle that owns the largest number of its hits (the
   *   lowest track id among equal counts); the purity is that fraction. A track is matched if its purity is at
   *   least `min_purity` of the global sand::tracker::validation::truth_comparison; among the matched tracks of one
   *   particle the one with the highest purity, then the most owned hits, then the first in the collection, is the
   *   primary match, the others are clones. A track that is not matched is a fake
   *   (sand::tracker::validation::associate(), classify()).
   * - **Reconstructable.** A charged particle of the truth with at least `reconstructable.min_hits` owned digits in at
   *   least `reconstructable.min_stations_with_digits` stations with digits (tracker stations where it owns at least
   *   one digit, not every station it crosses): the denominator of the efficiency. The efficiency is the
   *   fraction of them with a primary match.
   * - **Validated fit.** One of the fits of each track, chosen with `fit`: the one with the mass of the true particle
   *   ("own_mass"; as a pion for a particle that is not a muon, a pion or a proton), or the one as a pion ("pion").
   * - **Start of the track.** Its first plane along the motion. The true state there is the state of the particle from
   *   the first digit of the track on that plane that it owns
   *   (sand::tracker::mc_truth::particle_truth::digit_states); if it owns none, its crossing of the plane closest in
   *   time to the fitted time (the true time of the first digit of the plane if the fit failed).
   * - **Fit quality**, for the primary matches: success rate, dp/p, the residuals (fit - true) of x, y, tx, ty, q/p and
   *   t at the start of the track and their pulls with the stored covariance, chi2/ndf, and the fraction of the digits
   *   of the particle on the true side of the wire (a hit of weight 0 has no side: wrong). In the summary: core
   *   mean and sigma (mean and rms iterated 10 times within 3 rms, as in the studies of docs/kalman/validation.md),
   *   median and half width 16-84% (quantiles linearly interpolated), and the tails: the fraction of
   *   |dp/p - core mean| beyond 3 core sigma, of |pull| beyond 3.
   * - **Fits as each particle.** For each one: status, chi2/ndf, and dp/p and the q/p pull at the start of the track.
   * - **Electrons.** Efficiency of e±, and dp/p in bins of the true fraction of energy radiated in the tracker: the
   *   photon daughters of at least `electrons.photon_threshold`
   *   emitted between the first and the last digit of the particle (photon_fraction, complete above the gamma
   *   threshold of edep-sim, 10 MeV), and the fraction of energy lost between them from the true momentum, ionisation
   *   included (loss_fraction).
   * - **Per true particle.** The stations with digits, how it ends, and the vertex of its interaction: from
   *   sand::genie_reader if `genie` is true (EvtVtx and the target nucleus), otherwise the first point of its primary
   *   ancestor; the kind of volume of the vertex (sand::tracker::mc_truth::end_volume_kind()) and, in a target, its
   *   material.
   *
   * \subsection Output
   * The ROOT file `output.root` holds:
   * - the ntuple `tracks`, one row per track (sand::tracker::track_validation::track_row), and the ntuple
   *   `particles`, one row per reconstructable particle (sand::tracker::track_validation::particle_row);
   * - the efficiencies (TEfficiency) `efficiency_p` and `efficiency_theta` versus the momentum and polar angle at
   *   production, and the rates per track `fake_rate_p`, `clone_rate_p` versus the true momentum at the start of the
   *   track of the associated particle;
   * - the histograms `purity`, `dp_over_p`, `pull_x`, `pull_y`, `pull_tx`, `pull_ty`, `pull_qop`, `pull_t`, `chi2_ndf`,
   *   `dp_over_p_vs_p` of the fitted primary matches, and for e± `electron_photon_fraction`,
   *   `electron_loss_fraction` (reconstructable e±), `electron_dp_over_p_vs_photon_fraction` and
   *   `electron_dp_over_p_vs_loss_fraction` (fitted primary matches).
   *
   * The JSON summary `output.summary` holds the main numbers of the job (one sample); the script
   * tools/validation_summary.py compares two summaries or prints a table of several. Both files are written at the end
   * of the job.
   *
   * \subsection Configuration
   * Every key is required and there is no default in the code: a missing key, a value of the wrong type or out of its
   * range throws std::invalid_argument with a message that names the module and the key. The reference values are
   * those of the studies, with their justification; a job or a test may set other values for its scenario
   * (docs/tracker/configuration.md).
   *
   * | Name                                       | Type            | Unit     | Range     | Description              |
   * |--------------------------------------------|-----------------|----------|-----------|--------------------------|
   * | `reconstructable.min_hits`                 | `int`           | digits   | >= 1      | Least owned digits       |
   * | `reconstructable.min_stations_with_digits` | `int`           | stations | >= 1      | Least stations hit       |
   * | `electrons.photon_threshold`               | `double`        | MeV      | >= 0      | Least photon energy      |
   * | `genie`                                    | `bool`          |          |           | Vertex from genie_reader |
   * | `fit`                                      | `string`        |          | (**)      | The validated fit        |
   * | `label`                                    | `string`        |          |           | Name of the sample       |
   * | `output.root`                              | `string`        |          | nonempty  | ROOT file, recreated     |
   * | `output.summary`                           | `string`        |          | nonempty  | JSON summary, recreated  |
   * | `binning.momentum`                         | `[n, min, max]` | MeV      | max > min | Momentum                 |
   * | `binning.theta`                            | `[n, min, max]` | rad      | max > min | Polar angle              |
   * | `binning.dp_over_p`                        | `[n, min, max]` |          | max > min | dp/p                     |
   * | `binning.pull`                             | `[n, min, max]` |          | max > min | Pulls                    |
   * | `binning.chi2_ndf`                         | `[n, min, max]` |          | max > min | chi2/ndf                 |
   * | `binning.purity`                           | `[n, min, max]` |          | max > min | Purity                   |
   * | `binning.radiated_fraction`                | `[n, min, max]` |          | max > min | Radiated fraction (*)    |
   *
   * (*) Also the bins of the electron summary. The `binning` keys are the axes of the histograms, with n >= 1 bins.
   * Every number must be finite.
   *
   * (**) "own_mass" or "pion", see above.
   *
   * Reference values:
   *
   * | Name                                       | Reference                    | Justification                       |
   * |--------------------------------------------|------------------------------|-------------------------------------|
   * | `reconstructable.min_hits`                 | 10                           | Hand-chosen, issue 181 (1)          |
   * | `reconstructable.min_stations_with_digits` | 2                            | Hand-chosen, issue 181 (1)          |
   * | `electrons.photon_threshold`               | 10.0                         | Gamma threshold of edep-sim (2)     |
   * | `genie`                                    | false                        | Not every sample has GENIE (3)      |
   * | `fit`                                      | "pion"                       | The mass is not known (12)          |
   * | `label`                                    | ""                           | Each job sets its own (4)           |
   * | `output.root`                              | "track_validation.root"      | A file name; each job sets its own. |
   * | `output.summary`                           | "track_validation.json"      | A file name; each job sets its own. |
   * | `binning.momentum`                         | [40, 0.0, 4000.0]            | Presentation only (5)               |
   * | `binning.theta`                            | [36, 0.0, 3.141592653589793] | Presentation only (6)               |
   * | `binning.dp_over_p`                        | [200, -0.5, 0.5]             | Presentation only (7)               |
   * | `binning.pull`                             | [100, -10.0, 10.0]           | Presentation only (8)               |
   * | `binning.chi2_ndf`                         | [100, 0.0, 10.0]             | Presentation only (9)               |
   * | `binning.purity`                           | [20, 0.0, 1.0001]            | Presentation only (10)              |
   * | `binning.radiated_fraction`                | [10, 0.0, 1.0]               | Presentation only (11)              |
   *
   * (1) Hand-chosen definition of a reconstructable particle, issue 181 (docs/tracker/validation.md); the same in the
   * studies of issues 188, 189 and 190.
   *
   * (2) The gamma threshold of edep-sim: photons are recorded only above about 10 MeV, so the radiated fraction is
   * complete above it (docs/tracker/validation.md).
   *
   * (3) Without GENIE the vertex is the first point of the primary ancestor, which every sample has; the particle guns
   * have no GENIE record. A job on neutrino interactions with their GENIE record may set true.
   *
   * (4) A name of the sample in the summary; each job sets its own.
   *
   * (5) Presentation only, no selection depends on it: 40 bins of 100 MeV up to 4 GeV, the highest momentum of the
   * particle guns.
   *
   * (6) Presentation only, no selection depends on it: 36 bins of 5 deg over [0, pi].
   *
   * (7) Presentation only, no selection depends on it: 200 bins of 0.005 over [-0.5, 0.5].
   *
   * (8) Presentation only, no selection depends on it: 100 bins of 0.2 over [-10, 10].
   *
   * (9) Presentation only, no selection depends on it: 100 bins of 0.1 over [0, 10].
   *
   * (10) Presentation only, no selection depends on it: 20 bins of 0.05; the upper edge is above 1, so that a purity of
   * 1 is in the last bin.
   *
   * (11) Presentation only, no selection depends on it: 10 bins of 0.1; also the bins of the electron summary.
   *
   * (12) The particle of a found track is not known, and most are pions or muons. A job on the hits of the truth sets
   * "own_mass", to measure the fit alone.
   *
   * The output files are opened at configuration: a path that cannot be written stops the job there, and so does a
   * path already written by another instance of this module in the same program (two entries of the module in one job
   * must name their own `output.root` and `output.summary`).
   *
   * \subsection track_validation_writing Writing the output
   * ufw creates one instance of the module per entry of the job, runs all of them in one thread and offers no
   * end-of-job call to a process: the files are written in the destructor, at the end of the job. A failure there is
   * logged as an error and the files may be incomplete; it cannot stop the job, which has already ended.
   *
   * \subsection Dependencies
   * | Type                                          | Comment                                                        |
   * |-----------------------------------------------|----------------------------------------------------------------|
   * | `sand::edep_reader`                           | Truth of the event, a "contexts" local                         |
   * | `sand::genie_reader`                          | With `genie` only: vertex and target nucleus, "contexts" local |
   * | `sand::geoinfo`                               | Wires and stations of the tracker                              |
   * | `sand::root_tgeomanager`                      | Volumes of the end of each particle and of the vertex          |
   * | `sand::particle_table`                        | Charges, masses and names of the true particles                |
   * | `sand::tracker::validation::truth_comparison` | `min_purity`, registry of the output paths                     |
   *
   * \subsection Requirements
   * | Name     | Type                          | Comment                                                       |
   * |----------|-------------------------------|---------------------------------------------------------------|
   * | `digi`   | `sand::tracker::digits`       | Digits of the tracker, with their truth                       |
   * | `hits`   | `sand::tracker::tracker_hits` | The store `tracker_hits_store`, made from these digits        |
   * | `tracks` | `sand::tracker::tracks`       | The tracks to validate, whose hits are keys into that store   |
   *
   * \subsection Products
   * None: the output is the ROOT file and the summary.
   *
   * Example:
   * \code{.json}
   * {
   *   "sand::tracker::track_validation" : {
   *     "reconstructable" : { "min_hits" : 10, "min_stations_with_digits" : 2 },
   *     "electrons" : { "photon_threshold" : 10.0 },
   *     "genie" : false,
   *     "fit" : "pion",
   *     "label" : "gun_mu+_1000MeV",
   *     "output" : { "root" : "val.root", "summary" : "val.json" },
   *     "binning" : { "momentum" : [40, 0.0, 4000.0], "theta" : [36, 0.0, 3.141592653589793],
   *                   "dp_over_p" : [200, -0.5, 0.5], "pull" : [100, -10.0, 10.0], "chi2_ndf" : [100, 0.0, 10.0],
   *                   "purity" : [20, 0.0, 1.0001], "radiated_fraction" : [10, 0.0, 1.0] }
   *   },
   *   "reqs" : { "digi" : "drift_digi", "hits" : "tracker_hits_store", "tracks" : "tracker_tracks" },
   *   "prods" : {}
   * }
   * \endcode
   */
  track_validation::track_validation()
    : process({{"digi", "sand::tracker::digits"},
               {"hits", "sand::tracker::tracker_hits"},
               {"tracks", "sand::tracker::tracks"}},
              {}) {}

  namespace {

    constexpr std::string_view s_name = "sand::tracker::track_validation";

    /// The histograms with a binning key, binning.<name>
    constexpr const char* s_axis_names[] = {"momentum", "theta",  "dp_over_p",        "pull",
                                            "chi2_ndf", "purity", "radiated_fraction"};

    namespace val = sand::tracker::validation;
    namespace su  = sand::utils;
    namespace mc  = sand::tracker::mc_truth;
    using sand::tracker::track_validation_internal::s_pull_names;

    /// Polar angle from +z of a direction of slopes tx, ty and sign of p_z direction [rad].
    double polar_angle(double tx, double ty, int direction) {
      double const a = std::atan(std::hypot(tx, ty));
      return direction > 0 ? a : TMath::Pi() - a;
    }

    /// Kind of target of the node of a point, from the last component of its path.
    track_validation::target_material target_of(std::string_view path, mc::end_volume kind) {
      using tm = track_validation::target_material;
      if (kind != mc::end_volume::target) {
        return tm::none;
      }
      auto const slash = path.rfind('/');
      auto const node  = slash == std::string_view::npos ? path : path.substr(slash + 1);
      if (node.find("C3H6Target") != std::string_view::npos) {
        return tm::c3h6;
      }
      if (node.find("CTarget") != std::string_view::npos) {
        return tm::c;
      }
      return tm::other;
    }

    /// What the validation of a track reads of its event
    struct event_data {
      const sand::tracker::digits& digits;
      const tracker_hits& hits;
      const geoinfo::tracker_info& tracker;
      const mc::event_truth& truth;
    };

    /// The hits of a track on one plane
    struct track_plane {
      double z;
      std::vector<track_hit> hits;
    };

    /// The digit of a hit of a track, by position in the collection
    std::size_t digit_of(const track_hit& hit, const event_data& event) {
      std::size_t const key = hit.hit.get();
      if (key >= event.hits.size()) {
        UFW_ERROR("{}: a track has the hit {}, beyond the {} hits of the store.", s_name, key, event.hits.size());
      }
      std::size_t const digit = event.hits[key].digit();
      if (digit >= event.digits.size()) {
        UFW_ERROR("{}: hit {} is made from digit {}, beyond the {} digits: the hits must be made from these digits.",
                  s_name, key, digit, event.digits.size());
      }
      return digit;
    }

    /// The planes of a track along the motion, the order of its hits
    std::vector<track_plane> planes_of(const track& t, const event_data& event) {
      std::vector<track_plane> planes;
      for (auto const& hit : t.hits) {
        auto const& wire = event.tracker.wire_at(event.digits[digit_of(hit, event)].channel());
        double const z   = event.tracker.get_plane_by_z_order(event.tracker.place(wire).plane_along_z)->z;
        if (planes.empty() || planes.back().z != z) {
          planes.push_back({z, {}});
        }
        planes.back().hits.push_back(hit);
      }
      return planes;
    }

    /// The fit of a track to validate; pdg is that of the true particle, 0 if none
    const track_fit& fit_to_validate(const track& t, int pdg, bool own_mass) {
      constexpr int pion      = 211;
      const track_fit* chosen = nullptr;
      for (auto const& fit : t.fits) {
        if (own_mass && fit.particle == std::abs(pdg)) {
          return fit;
        }
        if (fit.particle == pion) {
          chosen = &fit;
        }
      }
      if (chosen == nullptr) {
        UFW_ERROR("{}: a track has no fit as a pion.", s_name);
      }
      return *chosen;
    }

    track_validation::fit_status status_of(const track_fit& fit) {
      return fit.failure.empty() ? track_validation::fit_status::succeeded : track_validation::fit_status::failed;
    }

    /// True state of a particle on a plane of the track: from the first hit there that it owns, otherwise its crossing
    /// of the plane closest in time to the fitted state (to the first hit if there is no state)
    const mc::plane_crossing* true_state(const mc::particle_truth& p, const track_plane& plane, const state* fitted,
                                         const event_data& event) {
      for (auto const& hit : plane.hits) {
        std::size_t const d = digit_of(hit, event);
        if (event.truth.digits[d].owner != p.track_id) {
          continue;
        }
        auto const it = std::find(p.digits.begin(), p.digits.end(), d);
        if (it != p.digits.end()) {
          auto const& crossing = p.digit_states[static_cast<std::size_t>(it - p.digits.begin())];
          return crossing ? &*crossing : nullptr;
        }
      }
      double const t = fitted != nullptr ? fitted->t() : event.truth.digits[digit_of(plane.hits.front(), event)].time;
      return p.crossing_at(plane.z, t);
    }

    /// How many hits of the particle have the right side, on the planes where it has a true state
    void check_sides(const std::vector<track_plane>& planes, const track_fit& fit, const mc::particle_truth& p,
                     const event_data& event, track_validation::track_row& row) {
      int correct = 0;
      for (std::size_t k = 0; k < planes.size(); ++k) {
        auto const* crossing = true_state(p, planes[k], &fit.states[k], event);
        if (crossing == nullptr) {
          continue;
        }
        state true_line; // the true position and slopes on the plane, all that wire_side() uses
        true_line.z   = crossing->z;
        true_line.par = state::vector_t(crossing->x, crossing->y, crossing->tx, crossing->ty, 0., 0.);
        for (auto const& hit : planes[k].hits) {
          std::size_t const d = digit_of(hit, event);
          if (event.truth.digits[d].owner != p.track_id) {
            continue;
          }
          auto const& wire = event.tracker.wire_at(event.digits[d].channel());
          ++row.sides_checked;
          // A hit of weight 0 has no side: the fit did not use it
          if (hit.weight > 0. && sign(hit.side) == kalman::wire_side(true_line, wire)) {
            ++correct;
          }
        }
      }
      row.sides_correct = row.sides_checked > 0 ? static_cast<double>(correct) / row.sides_checked : val::s_nan;
    }

    /// Every fit of the track against the true state at its start, if there is one
    void compare_every_fit(const track& t, const mc::plane_crossing* start, double charge,
                           track_validation::track_row& row) {
      for (auto const& fit : t.fits) {
        val::state_comparison comparison;
        if (start != nullptr && fit.failure.empty()) {
          comparison = val::compare_state(fit.states.front(), *start, charge);
        }
        row.hyp_code.push_back(fit.particle);
        row.hyp_status.push_back(static_cast<int>(status_of(fit)));
        row.hyp_chi2_ndf.push_back(fit.ndf > 0. ? fit.chi2 / fit.ndf : val::s_nan);
        row.hyp_dp_over_p.push_back(comparison.dp_over_p);
        row.hyp_pull_qop.push_back(comparison.pulls[state::QOP]);
      }
    }

  } // namespace

  void track_validation::configure(const ufw::config& cfg) {
    process::configure(cfg);
    // Every key is required: no defaults in the code. The types are checked as the keys are read
    // (common/utils/settings_reader.h), the ranges once all the keys are read, so that a key left out of the reading
    // fails them with its value not set
    auto& comparison               = instance<val::truth_comparison>();
    m_min_purity                   = comparison.min_purity();
    m_cut.min_hits                 = su::integer<std::size_t>(cfg, s_name, "reconstructable.min_hits");
    m_cut.min_stations_with_digits = su::integer<std::size_t>(cfg, s_name, "reconstructable.min_stations_with_digits");
    m_photon_threshold             = su::number(cfg, s_name, "electrons.photon_threshold");
    m_genie                        = su::boolean(cfg, s_name, "genie");
    m_own_mass                     = su::choice<bool>(cfg, s_name, "fit", {{"own_mass", true}, {"pion", false}});

    m_label        = su::text(cfg, s_name, "label");
    m_root_path    = su::text(cfg, s_name, "output.root");
    m_summary_path = su::text(cfg, s_name, "output.summary");

    m_axes.clear();
    for (auto const* name : s_axis_names) {
      std::string const key = std::string("binning.") + name;
      auto const& v         = su::required(cfg, s_name, key);
      if (!v.is_array() || v.size() != 3) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: '{}' must be [bins, min, max], got {}.", s_name, key, v.dump()));
      }
      m_axes[name] = {su::as_integer<int>(v[0], s_name, key + "[0]"), su::as_number(v[1], s_name, key + "[1]"),
                      su::as_number(v[2], s_name, key + "[2]")};
    }

    // The ranges, once all the keys are read: NaN, the sentinels and an empty path (not set) fail them
    su::check(s_name, val::check_common_settings(m_cut, m_root_path, m_summary_path));
    su::check(s_name, su::number("electrons.photon_threshold", m_photon_threshold, 0., true));
    for (auto const* name : s_axis_names) {
      auto const it = m_axes.find(name);
      axis const a  = it == m_axes.end() ? axis{} : it->second;
      if (a.bins < 1 || !std::isfinite(a.min) || !std::isfinite(a.max) || !(a.max > a.min)) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("{}: 'binning.{}' must be [bins >= 1, min, max > min], got [{}, {}, {}].", s_name, name,
                               a.bins, a.min, a.max));
      }
    }

    m_claims.claim(comparison, s_name, m_root_path);
    m_claims.claim(comparison, s_name, m_summary_path);
    m_summary.open(m_summary_path, std::ios::out | std::ios::trunc);
    if (!m_summary) {
      UFW_ERROR("{}: cannot open the summary file '{}' for writing.", s_name, m_summary_path);
    }
    m_file = std::make_unique<TFile>(m_root_path.c_str(), "RECREATE");
    if (m_file->IsZombie()) {
      m_file.reset();
      UFW_ERROR("{}: cannot open the ROOT file '{}' for writing.", s_name, m_root_path);
    }
    book();
  }

  /// \brief Associates the tracks of the event with the true particles and fills the ntuples and histograms.
  void track_validation::run() {
    auto const& digits  = get<sand::tracker::digits>("digi");
    auto const& hits    = get<sand::tracker::tracker_hits>("hits");
    auto const& tracks  = get<sand::tracker::tracks>("tracks");
    auto const& geo     = instance<sand::geoinfo>();
    auto const& tracker = geo.tracker();
    auto const& table   = instance<sand::particle_table>();
    auto const& tree    = instance<sand::edep_reader>();
    auto& navigator     = *instance<sand::root_tgeomanager>().navigator();
    long const event    = static_cast<long>(ufw::context::current()->id());
    ++m_events;

    auto const truth = mc::make_event_truth(tree, digits, geo, navigator, table);

    event_data const data{digits, hits, tracker, truth};

    // What the tracks and the particles need of each true particle: the part common to the validations (primary,
    // production, reconstructable), and the fractions of energy radiated and lost
    struct particle_info : val::particle_info {
      double photon_fraction{val::s_nan}; // radiated in photons, first to last digit
      double loss_fraction{val::s_nan};   // lost, first to last digit
    };
    std::map<int, particle_info> info;
    for (auto const& p : truth.particles) {
      std::set<std::size_t> stations; // indices along z (wire_place::station_index)
      for (std::size_t d : p.digits) {
        stations.insert(tracker.place(tracker.wire_at(digits[d].channel())).station_index);
      }
      auto const tr = tree.GetTrajectory(p.track_id);
      particle_info pi{val::make_particle_info(p, tr != tree.end() ? &*tr : nullptr, std::move(stations), m_cut)};
      if (tr != tree.end()) {
        if (!p.digits.empty()) {
          auto const& first = p.digit_states.front();
          auto const& last  = p.digit_states.back();
          double const mass = table.mass(p.pdg);
          if (first && last) {
            pi.loss_fraction = mc::energy_loss_fraction(first->p, last->p, mass);
          }
          std::vector<mc::emitted_photon> photons;
          for (auto const& child : tr->GetChildrenTrajectories()) {
            if (child.GetPDGCode() != 22) {
              continue;
            }
            auto const points = child.GetTrajectoryPointsVect();
            if (!points.empty()) {
              photons.push_back({points.front().GetPosition().T(), child.GetInitialMomentum().T()});
            }
          }
          double const t_a = truth.digits[p.digits.front()].time;
          double const t_b = truth.digits[p.digits.back()].time;
          pi.photon_fraction =
              first ? mc::radiated_fraction(photons, t_a, t_b, m_photon_threshold, std::hypot(first->p, mass))
                    : val::s_nan;
        }
      }
      if (m_names.find(p.pdg) == m_names.end()) {
        m_names[p.pdg] = table.at(p.pdg).name;
      }
      info.emplace(p.track_id, std::move(pi));
    }

    // Association and classes of the tracks
    std::vector<val::association> assoc;
    for (auto const& t : tracks) {
      std::vector<std::size_t> track_digits;
      for (auto const& hit : t.hits) {
        track_digits.push_back(digit_of(hit, data));
      }
      assoc.push_back(val::associate(track_digits, truth.digits, m_min_purity));
    }
    auto const classes = val::classify(assoc);

    for (std::size_t i = 0; i < tracks.size(); ++i) {
      auto const& t     = tracks[i];
      auto const& a     = assoc[i];
      auto const pit    = info.find(a.particle);
      auto const& fit   = fit_to_validate(t, pit != info.end() ? pit->second.truth->pdg : 0, m_own_mass);
      bool const fitted = fit.failure.empty();
      auto const planes = planes_of(t, data);
      if (planes.empty() || (fitted && fit.states.size() != planes.size())) {
        UFW_ERROR("{}: track {} has {} planes with hits and {} states.", s_name, i, planes.size(), fit.states.size());
      }
      auto& r          = m_track_row;
      r                = track_row{};
      r.event          = event;
      r.index          = static_cast<int>(i);
      r.status         = static_cast<int>(status_of(fit));
      r.status_reason  = fit.failure;
      r.fit_hypothesis = fit.particle;
      r.z_direction    = planes.back().z > planes.front().z ? 1 : -1;
      r.sites          = static_cast<int>(planes.size());
      r.hits           = static_cast<int>(a.hits);
      r.particle       = a.particle;
      r.owned          = static_cast<int>(a.owned);
      r.purity         = a.purity;
      r.track_class    = static_cast<int>(classes[i]);
      r.chi2           = fit.chi2;
      r.ndf            = fit.ndf;

      if (pit != info.end()) {
        auto const& pi     = pit->second;
        auto const& p      = *pi.truth;
        r.pdg              = p.pdg;
        r.charge           = p.charge;
        r.primary          = pi.primary;
        r.reconstructable  = pi.reconstructable;
        r.p_production     = pi.p_production;
        r.theta_production = pi.theta_production;
        r.photon_fraction  = pi.photon_fraction;
        r.loss_fraction    = pi.loss_fraction;
        auto const* start  = true_state(p, planes.front(), fitted ? &fit.states.front() : nullptr, data);
        if (start != nullptr) {
          r.p_start     = start->p;
          r.theta_start = polar_angle(start->tx, start->ty, start->direction);
        }
        if (fitted && start != nullptr) {
          auto const c = val::compare_state(fit.states.front(), *start, p.charge);
          r.dp_over_p  = c.dp_over_p;
          r.pulls      = c.pulls;
          r.residuals  = c.residuals;
        }
        if (fitted) {
          check_sides(planes, fit, p, data, r);
        }
        compare_every_fit(t, start, p.charge, r);
      }

      // Histograms
      if (std::isfinite(r.purity)) {
        m_h1["purity"]->Fill(r.purity);
      }
      if (std::isfinite(r.p_start)) {
        m_eff["fake_rate_p"]->Fill(classes[i] == val::track_class::fake, r.p_start);
        m_eff["clone_rate_p"]->Fill(classes[i] == val::track_class::clone, r.p_start);
      }
      if (classes[i] == val::track_class::matched && fitted) {
        m_h1["dp_over_p"]->Fill(r.dp_over_p);
        for (std::size_t k = 0; k < state::s_dim; ++k) {
          m_h1[std::string("pull_") + s_pull_names[k]]->Fill(r.pulls[k]);
        }
        if (r.ndf > 0.) {
          m_h1["chi2_ndf"]->Fill(r.chi2 / r.ndf);
        }
        m_h2["dp_over_p_vs_p"]->Fill(r.p_start, r.dp_over_p);
        if (sand::is_electron(r.pdg)) {
          m_h2["electron_dp_over_p_vs_photon_fraction"]->Fill(r.photon_fraction, r.dp_over_p);
          m_h2["electron_dp_over_p_vs_loss_fraction"]->Fill(r.loss_fraction, r.dp_over_p);
        }
      }
      m_tracks_tree->Fill();
      m_track_rows.push_back(r);
    }

    // Reconstructable particles
    std::size_t const particles_before = m_particle_rows.size();
    std::map<int, int> primary_match, clones;
    for (std::size_t i = 0; i < tracks.size(); ++i) {
      if (classes[i] == val::track_class::matched) {
        primary_match[assoc[i].particle] = static_cast<int>(i);
      } else if (classes[i] == val::track_class::clone) {
        ++clones[assoc[i].particle];
      }
    }
    std::function<int(int)> top_ancestor = [&](int id) {
      auto const tr = tree.GetTrajectory(id);
      if (tr == tree.end() || tr->GetParentId() < 0) {
        return id;
      }
      return top_ancestor(tr->GetParentId());
    };
    for (auto const& [id, pi] : info) {
      if (!pi.reconstructable) {
        continue;
      }
      auto const& p            = *pi.truth;
      auto& q                  = m_particle_row;
      q                        = particle_row{};
      q.event                  = event;
      q.track_id               = id;
      q.pdg                    = p.pdg;
      q.charge                 = p.charge;
      q.primary                = pi.primary;
      q.hits                   = static_cast<int>(p.digits.size());
      q.n_stations_with_digits = static_cast<int>(pi.stations_with_digits.size());
      q.p_production     = pi.p_production;
      q.theta_production = pi.theta_production;
      q.p_first          = !p.digit_states.empty() && p.digit_states.front() ? p.digit_states.front()->p : val::s_nan;
      auto const m       = primary_match.find(id);
      q.found            = m != primary_match.end();
      q.track            = q.found ? m->second : -1;
      q.purity           = q.found ? assoc[static_cast<std::size_t>(m->second)].purity : val::s_nan;
      q.clones           = clones.count(id) ? clones.at(id) : 0;
      q.stops            = p.stops_in_tracker();
      q.end_volume       = static_cast<int>(p.end);
      q.photon_fraction  = pi.photon_fraction;
      q.loss_fraction    = pi.loss_fraction;

      // Vertex of the interaction of the particle
      auto const tr = tree.GetTrajectory(top_ancestor(id));
      if (m_genie && tr != tree.end()) {
        auto const& genie = instance<sand::genie_reader>();
        for (std::size_t k = 0; k < genie.events_.size(); ++k) {
          if (genie.events_[k].InteractionNumber_ != tr->GetInteractionNumber()) {
            continue;
          }
          constexpr double m_to_mm = 1000.;
          q.vertex_x               = genie.events_[k].EvtVtx_[0] * m_to_mm;
          q.vertex_y               = genie.events_[k].EvtVtx_[1] * m_to_mm;
          q.vertex_z               = genie.events_[k].EvtVtx_[2] * m_to_mm;
          if (k < genie.stdHeps_.size() && genie.stdHeps_[k].Pdg_.size() > 1) {
            q.nucleus_pdg = genie.stdHeps_[k].Pdg_[static_cast<int>(StdHepIndex::tgt)];
          }
          break;
        }
      } else if (tr != tree.end()) {
        auto const points = tr->GetTrajectoryPointsVect();
        if (!points.empty()) {
          q.vertex_x = points.front().GetPosition().X();
          q.vertex_y = points.front().GetPosition().Y();
          q.vertex_z = points.front().GetPosition().Z();
        }
      }
      if (std::isfinite(q.vertex_x)) {
        navigator.FindNode(q.vertex_x, q.vertex_y, q.vertex_z);
        std::string const path = navigator.GetPath();
        auto const kind        = mc::end_volume_kind(path, tracker.path());
        q.vertex_volume        = static_cast<int>(kind);
        q.vertex_target        = static_cast<int>(target_of(path, kind));
      }

      if (std::isfinite(q.p_production)) {
        m_eff["efficiency_p"]->Fill(q.found, q.p_production);
        m_eff["efficiency_theta"]->Fill(q.found, q.theta_production);
      }
      if (sand::is_electron(q.pdg)) {
        m_h1["electron_photon_fraction"]->Fill(q.photon_fraction);
        m_h1["electron_loss_fraction"]->Fill(q.loss_fraction);
      }
      m_particles_tree->Fill();
      m_particle_rows.push_back(q);
    }

    UFW_DEBUG("{}: event {}: {} tracks, {} reconstructable particles.", s_name, event, tracks.size(),
              m_particle_rows.size() - particles_before);
  }

  track_validation::~track_validation() {
    // The end of the job. No exception may leave a destructor: failures are logged as errors.
    if (m_summary.is_open()) {
      try {
        write_summary();
        if (m_summary.fail()) {
          val::log_write_failure(s_name, "summary", m_summary_path, "the stream failed");
        } else {
          UFW_INFO("{}: {} events, {} tracks, {} reconstructable particles; summary in {}.", s_name, m_events,
                   m_track_rows.size(), m_particle_rows.size(), m_summary_path);
        }
      } catch (const std::exception& e) {
        val::log_write_failure(s_name, "summary", m_summary_path, e.what());
      } catch (...) {
        val::log_write_failure(s_name, "summary", m_summary_path, "unknown exception");
      }
    }
    if (m_file) {
      val::close_root_file(s_name, *m_file, m_root_path);
    }
    // m_claims frees the output paths
  }

} // namespace sand::tracker

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::tracker::track_validation)
