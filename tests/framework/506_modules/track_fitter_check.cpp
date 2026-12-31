#include <tracker/track.h>
#include <tracker/track_candidate.h>
#include <tracker/wire_hit.h>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <cmath>
#include <cstddef>
#include <set>
#include <vector>

namespace sand::test {

  /**
   * Checks the tracks of sand::tracker::track_fitter on the candidates of sand::tracker::ideal_candidates
   * (506_tracker_track_fitter.json). No candidate of the sample is discarded, so track n is that of candidate n:
   * - it has the slice and the hits of its candidate, ordered along the motion, with weights from 0 to 1;
   * - it has three fits, as a muon, as a pion and as a proton. A fit that succeeded has one state on each plane with a
   *   hit, along the motion, a chi2, and the sum of the weights minus 6 as ndf; one that failed has a reason, and no
   *   state, chi2 or ndf;
   * - the fit as the particle that followed the candidate succeeded.
   * The accuracy is not checked here: four events are too few. The standalone tests check it on tracks of known errors.
   * Context k has exactly tracks[k] tracks.
   *
   * Configuration: `tracks`, one count per context.
   */
  class track_fitter_check : public ufw::process {
   public:
    track_fitter_check()
      : process({{"hits", "sand::tracker::tracker_hits"},
                 {"candidates", "sand::tracker::track_candidates"},
                 {"tracks", "sand::tracker::tracks"}},
                {}) {}

    void configure(const ufw::config& cfg) override {
      process::configure(cfg);
      m_tracks = cfg.at("tracks").get<std::vector<std::size_t>>();
    }

    void run() override;

   private:
    std::vector<std::size_t> m_tracks;
  };

  namespace {

    using sand::tracker::track;
    using sand::tracker::track_candidate;
    using sand::tracker::track_fit;
    using sand::tracker::tracker_hits;

    void check_hits(const track& t, const track_candidate& candidate) {
      std::set<std::size_t> of_track, of_candidate;
      for (auto const& hit : t.hits) {
        of_track.insert(hit.hit.get());
        UFW_ASSERT(hit.weight >= 0. && hit.weight <= 1., "The weight of a hit is {}.", hit.weight);
      }
      for (auto const& key : candidate.hits) {
        of_candidate.insert(key.get());
      }
      UFW_ASSERT(of_track == of_candidate && t.hits.size() == of_candidate.size(),
                 "The track does not have the hits of its candidate, each once.");
    }

    /// The z of the planes with a hit, which must be ordered along the motion
    std::vector<double> planes_of(const track& t, int z_direction, const tracker_hits& hits,
                                  const geoinfo::tracker_info& tracker) {
      std::vector<double> planes;
      for (auto const& hit : t.hits) {
        auto const& wire = tracker.wire_at(hits[hit.hit.get()].channel());
        double const z   = tracker.planes(*wire.parent)[tracker.place(wire).plane_index].z;
        UFW_ASSERT(planes.empty() || (z - planes.back()) * z_direction >= 0.,
                   "The hits of the track are not ordered along the motion.");
        if (planes.empty() || planes.back() != z) {
          planes.push_back(z);
        }
      }
      return planes;
    }

    void check_fit(const track_fit& fit, const track& t, const std::vector<double>& planes) {
      if (!fit.failure.empty()) {
        UFW_ASSERT(fit.states.empty() && std::isnan(fit.chi2) && std::isnan(fit.ndf),
                   "The failed fit as {} has a result.", fit.particle);
        return;
      }
      UFW_ASSERT(fit.states.size() == planes.size(), "The fit as {} has {} states on {} planes.", fit.particle,
                 fit.states.size(), planes.size());
      for (std::size_t k = 0; k < planes.size(); ++k) {
        UFW_ASSERT(fit.states[k].z == planes[k], "State {} of the fit as {} is not on its plane.", k, fit.particle);
      }
      double sum_of_weights = 0.;
      for (auto const& hit : t.hits) {
        sum_of_weights += hit.weight;
      }
      UFW_ASSERT(fit.chi2 >= 0. && std::abs(fit.ndf - (sum_of_weights - 6.)) < 1e-9,
                 "The fit as {} has chi2 {} and ndf {}, the sum of the weights is {}.", fit.particle, fit.chi2, fit.ndf,
                 sum_of_weights);
    }

  } // namespace

  void track_fitter_check::run() {
    auto const context     = ufw::context::current()->id();
    auto const& hits       = get<tracker_hits>("hits");
    auto const& candidates = get<sand::tracker::track_candidates>("candidates");
    auto const& tracks     = get<sand::tracker::tracks>("tracks");
    auto const& tracker    = instance<sand::geoinfo>().tracker();
    UFW_ASSERT(context < m_tracks.size() && tracks.size() == m_tracks[context] && tracks.size() == candidates.size(),
               "Context {}: {} tracks from {} candidates.", context, tracks.size(), candidates.size());
    for (std::size_t n = 0; n < tracks.size(); ++n) {
      auto const& t = tracks[n];
      UFW_ASSERT(t.slice == candidates[n].slice, "Track {} is in slice {}, its candidate in {}.", n, t.slice,
                 candidates[n].slice);
      check_hits(t, candidates[n]);
      auto const planes = planes_of(t, sign(candidates[n].state.motion), hits, tracker);
      UFW_ASSERT(t.fits.size() == 3 && t.fits[0].particle == 13 && t.fits[1].particle == 211
                     && t.fits[2].particle == 2212,
                 "Track {} does not have the fits as a muon, a pion and a proton.", n);
      for (auto const& fit : t.fits) {
        check_fit(fit, t, planes);
        UFW_ASSERT(fit.particle != candidates[n].particle || fit.failure.empty(), "Track {}: the fit as {} failed: {}.",
                   n, fit.particle, fit.failure);
      }
    }
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::track_fitter_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::track_fitter_check)
