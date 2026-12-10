#include <tracker/digi.h>
#include <tracker/hit.h>
#include <tracker/track.h>

#include <edep_reader/edep_reader.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <kalman/track_conversion.hpp>
#include <mc_truth/mc_truth.hpp>
#include <particle_table/particle_table.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <vector>

namespace sand::test {

  /**
   * Checks the tracks of sand::tracker::tracker_ideal_tracks (406_tracker_ideal_tracks.json) against the truth of the
   * digits, recomputed with sand::tracker::mc_truth::make_event_truth().
   *
   * In each context:
   * - one track per true charged particle with at least `min_hits` digits, in increasing track id: the particle of a
   *   track is the owner of the digit of its first hit;
   * - every hit of a track is a digit owned by its particle, entered twice (the two sides); the sites are strictly
   *   monotonic in z in the direction z_direction, and every digit of the particle up to the last site is on the
   *   track (the track is cut only where the particle turns back in z);
   * - every track passes sand::tracker::track::validate();
   * - the fit hypothesis is the PDG code of the particle without sign, the direction the truth rule (against the
   *   motion if and only if the particle stops in the tracker);
   * - a track of an electron or positron has status not_fitted, the reason of the module and no hypothesis summary;
   * - any other track is fitted or failed, with its summary.
   *
   * At the last context, the totals over the job: the number of tracks and of electron tracks (`tracks`,
   * `electrons`, fixed by the truth of the sample), and at least one fitted track and one fit against the motion.
   *
   * Configuration: `min_hits` as in the module; `contexts`, the number of contexts of the job; `tracks` and
   * `electrons`, the expected totals.
   */
  class ideal_tracks_check : public ufw::process {
   public:
    ideal_tracks_check()
      : process({{"digi", "sand::tracker::digits"},
                 {"hits", "sand::tracker::tracker_hits"},
                 {"tracks", "sand::tracker::tracks"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_min_hits  = cfg.at("min_hits").get<std::size_t>();
      m_contexts  = cfg.at("contexts").get<std::size_t>();
      m_expected  = cfg.at("tracks").get<std::size_t>();
      m_electrons = cfg.at("electrons").get<std::size_t>();
    }

    void run() override {
      namespace kf = sand::tracker::kalman;
      using sand::tracker::track;
      auto const& digits  = get<sand::tracker::digits>("digi");
      auto const& tracks  = get<sand::tracker::tracks>("tracks");
      auto const& geo     = instance<sand::geoinfo>();
      auto const& tracker = geo.tracker();
      auto const truth    = sand::tracker::mc_truth::make_event_truth(instance<sand::edep_reader>(), digits, geo,
                                                                      *instance<sand::root_tgeomanager>().navigator(),
                                                                      instance<sand::particle_table>());
      auto const plane_z  = [&](std::size_t i) {
        return kf::to_wire_geometry(tracker.wire_at(digits[i].channel())).z();
      };

      std::vector<const sand::tracker::mc_truth::particle_truth*> expected;
      for (auto const& p : truth.particles) {
        if (p.digits.size() >= m_min_hits) {
          expected.push_back(&p);
        }
      }
      if (tracks.size() != expected.size()) {
        UFW_ERROR("ideal_tracks_check: {} tracks, {} true charged particles with at least {} digits.", tracks.size(),
                  expected.size(), m_min_hits);
      }
      for (std::size_t n = 0; n < tracks.size(); ++n) {
        auto const& t = tracks[n];
        auto const& p = *expected[n];
        t.validate();
        if (t.sites.empty() || t.sites.front().hits.empty()) {
          UFW_ERROR("ideal_tracks_check: track {} has no site or no hit.", n);
        }
        if (truth.digits[t.sites.front().hits.front().hit.get()].owner != p.track_id) {
          UFW_ERROR("ideal_tracks_check: track {} is not the track of particle {}.", n, p.track_id);
        }
        // hits: owned by the particle, two sides each; sites monotonic in z_direction
        std::size_t on_track = 0;
        for (std::size_t k = 0; k < t.sites.size(); ++k) {
          auto const& s = t.sites[k];
          if (k > 0 && !((s.z - t.sites[k - 1].z) * t.z_direction > 0.)) {
            UFW_ERROR("ideal_tracks_check: track {}: site {} is not after the previous one in z_direction {}.", n, k,
                      t.z_direction);
          }
          if (s.hits.size() % 2 != 0) {
            UFW_ERROR("ideal_tracks_check: track {}: site {} has an odd number of hits on track.", n, k);
          }
          for (std::size_t c = 0; c < s.hits.size(); c += 2) {
            std::size_t const i = s.hits[c].hit.get();
            if (s.hits[c + 1].hit.get() != i || s.hits[c].side == s.hits[c + 1].side) {
              UFW_ERROR("ideal_tracks_check: track {}: digit {} does not appear once per side.", n, i);
            }
            if (truth.digits[i].owner != p.track_id) {
              UFW_ERROR("ideal_tracks_check: track {}: digit {} belongs to particle {}, not {}.", n, i,
                        truth.digits[i].owner, p.track_id);
            }
            if (std::abs(plane_z(i) - s.z) > sand::tracker::mc_truth::s_plane_tolerance) {
              UFW_ERROR("ideal_tracks_check: track {}: digit {} is not on the plane of site {}.", n, i, k);
            }
            ++on_track;
          }
        }
        // the digits of the particle not on the track come after the cut: the track has a prefix of them
        for (std::size_t k = 0; k < on_track; ++k) {
          bool found = false;
          for (auto const& s : t.sites) {
            for (auto const& h : s.hits) {
              found = found || h.hit.get() == p.digits[k];
            }
          }
          if (!found) {
            UFW_ERROR("ideal_tracks_check: track {}: digit {} of the particle, before the cut, is not on the track.", n,
                      p.digits[k]);
          }
        }
        m_truncated += on_track < p.digits.size() ? 1 : 0;

        if (t.fit_hypothesis != std::abs(p.pdg)) {
          UFW_ERROR("ideal_tracks_check: track {}: fit hypothesis {}, the particle is {}.", n, t.fit_hypothesis, p.pdg);
        }
        bool const against = t.direction == track::fit_direction::against_motion;
        if (std::abs(p.pdg) == 11) {
          ++m_electron_tracks;
          if (t.status != track::fit_status::not_fitted || t.reason != s_electron_reason || !t.hypotheses.empty()) {
            UFW_ERROR("ideal_tracks_check: track {} of PDG {}: status {}, reason '{}', {} summaries; expected "
                      "not_fitted, '{}' and none.",
                      n, p.pdg, static_cast<int>(t.status), t.reason, t.hypotheses.size(), s_electron_reason);
          }
        } else {
          if (t.status == track::fit_status::not_fitted) {
            UFW_ERROR("ideal_tracks_check: track {} of PDG {} is not fitted: {}.", n, p.pdg, t.reason);
          }
          if (against != p.stops_in_tracker()) {
            UFW_ERROR("ideal_tracks_check: track {}: fitted {} the motion, the particle stops in the tracker: {}.", n,
                      against ? "against" : "along", p.stops_in_tracker());
          }
          m_fitted += t.fitted() ? 1 : 0;
          m_against += against ? 1 : 0;
        }
        ++m_tracks;
      }
      UFW_INFO("ideal_tracks_check: {} tracks checked in this context.", tracks.size());

      if (++m_runs == m_contexts) {
        UFW_INFO("ideal_tracks_check: {} tracks, {} of electrons or positrons, {} fitted, {} fits against the motion, "
                 "{} cut where the particle turns back.",
                 m_tracks, m_electron_tracks, m_fitted, m_against, m_truncated);
        if (m_tracks != m_expected || m_electron_tracks != m_electrons) {
          UFW_ERROR("ideal_tracks_check: {} tracks and {} of electrons or positrons, expected {} and {}.", m_tracks,
                    m_electron_tracks, m_expected, m_electrons);
        }
        if (m_fitted == 0 || m_against == 0) {
          UFW_ERROR("ideal_tracks_check: {} fitted tracks and {} fits against the motion: the sample must have both.",
                    m_fitted, m_against);
        }
      }
    }

   private:
    /// The reason of sand::tracker::tracker_ideal_tracks for the tracks of electrons and positrons
    static constexpr const char* s_electron_reason =
        "not fitted: electron and positron hypotheses are not supported until the electron energy-loss model exists "
        "(issue 174)";

    std::size_t m_min_hits{};
    std::size_t m_contexts{};
    std::size_t m_expected{};
    std::size_t m_electrons{};
    std::size_t m_runs{};
    std::size_t m_tracks{};
    std::size_t m_electron_tracks{};
    std::size_t m_fitted{};
    std::size_t m_against{};
    std::size_t m_truncated{};
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ideal_tracks_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ideal_tracks_check)
