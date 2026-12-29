// First: it includes common/version.h (through the sandreco data headers) before the ufw headers
#include "hypothesis_summary.hpp"
#include "track_conversion.hpp"

#include <ufw/utils.hpp>

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>

namespace sand::tracker::kalman {

  namespace {

    using tracker_track = sand::tracker::track;

    /// Position, in the order of the motion, of site k of a track whose sites are in the given order
    std::size_t motion_index(std::size_t k, std::size_t n, fit_direction order) {
      return order == fit_direction::along_motion ? k : n - 1 - k;
    }

    /// Whether the sites of trk, taken in the given order with respect to the motion, have the z of the sites of t
    bool same_sites(const track& trk, const tracker_track& t, fit_direction order) {
      auto const n = trk.sites.size();
      for (std::size_t k = 0; k < n; ++k) {
        if (trk.sites[k].z != t.sites[motion_index(k, n, order)].z
            || trk.sites[k].candidates.size() != t.sites[motion_index(k, n, order)].hits.size()) {
          return false;
        }
      }
      return true;
    }

  } // namespace

  int stored_hypothesis(int fit_hypothesis) {
    if (fit_hypothesis == 0) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman: the PDG code of the fit hypothesis must not be zero");
    }
    return std::abs(fit_hypothesis);
  }

  tracker_track::hypothesis_fit hypothesis_summary(const track& trk, const daf_outcome& outcome, int code) {
    tracker_track::hypothesis_fit h;
    h.hypothesis = code;
    h.status     = to_tracker_status(outcome.status);
    if (!outcome.ok()) {
      h.status_reason = outcome.reason;
      return h;
    }
    auto const& fit = trk.fit;
    h.chi2          = fit.chi2;
    h.ndf           = fit.ndf;
    if (!fit.states.empty()) {
      auto const& first = fit.direction == fit_direction::along_motion ? fit.states.front() : fit.states.back();
      h.qop             = first.qop();
      h.qop_sigma       = std::sqrt(first.cov(state::QOP, state::QOP));
    }
    return h;
  }

  void add_hypothesis_fit(tracker_track& t, const track& trk, const daf_outcome& outcome, int fit_hypothesis) {
    auto const code = stored_hypothesis(fit_hypothesis);
    if (code == t.fit_hypothesis) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: {} is the fit hypothesis of the track, whose "
                             "fit is the one in the sites (to_tracker_track())",
                             code));
    }
    if (t.find_hypothesis(code) != nullptr) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: the track already has a summary of the "
                             "hypothesis {}",
                             code));
    }
    if (trk.sites.size() != t.sites.size()) {
      UFW_EXCEPT(std::invalid_argument,
                 fmt::format("sand::tracker::kalman::add_hypothesis_fit: the fit has {} sites, the track {}",
                             trk.sites.size(), t.sites.size()));
    }
    // The same sites: in the order of the fit if it succeeded, in either order if it failed (no result to tell it)
    bool const same = outcome.ok() ? same_sites(trk, t, trk.fit.direction)
                                   : same_sites(trk, t, fit_direction::along_motion)
                                         || same_sites(trk, t, fit_direction::against_motion);
    if (!same) {
      UFW_EXCEPT(std::invalid_argument,
                 "sand::tracker::kalman::add_hypothesis_fit: the sites of the fit are not those of the track");
    }
    if (outcome.ok()) {
      if (trk.fit.states.size() != trk.sites.size()) {
        UFW_EXCEPT(std::invalid_argument,
                   "sand::tracker::kalman::add_hypothesis_fit: the fit result does not have one state per site");
      }
      auto const& first =
          trk.fit.direction == fit_direction::along_motion ? trk.fit.states.front() : trk.fit.states.back();
      if (sign(first.motion) != t.z_direction) {
        UFW_EXCEPT(std::invalid_argument,
                   fmt::format("sand::tracker::kalman::add_hypothesis_fit: the direction of p_z of the fit is {}, "
                               "not {}",
                               sign(first.motion), t.z_direction));
      }
    }
    t.hypotheses.push_back(hypothesis_summary(trk, outcome, code));
  }

} // namespace sand::tracker::kalman
