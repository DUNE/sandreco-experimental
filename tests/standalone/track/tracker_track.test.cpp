#define BOOST_TEST_MODULE tracker_track
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <tracker/track.h>
#include <tracker/wire_hit.h>

#include <cmath>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

// sand::tracker::track without the Kalman library: the compact covariance, the content of a track that is not
// fitted, the rules of the fit hypothesis and of the hypothesis summaries (validate()), and the default constructed
// sand::tracker::wire_hit. The conversions from and to the Kalman track are tested in tests/standalone/kalman_engine.

using sand::tracker::track;

BOOST_AUTO_TEST_CASE(covariance_index_is_a_bijection_of_the_lower_triangle) {
  std::set<std::size_t> used;
  for (std::size_t i = 0; i < track::state_size; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      auto const k = track::covariance_index(i, j);
      BOOST_TEST(k < track::covariance_size);
      BOOST_TEST(track::covariance_index(j, i) == k); // symmetric
      used.insert(k);
    }
  }
  BOOST_TEST(used.size() == track::covariance_size); // every slot used once
  // Row by row: (x,x) (y,x) (y,y) (tx,x) ... (t,t)
  BOOST_TEST(track::covariance_index(track::X, track::X) == 0u);
  BOOST_TEST(track::covariance_index(track::Y, track::X) == 1u);
  BOOST_TEST(track::covariance_index(track::Y, track::Y) == 2u);
  BOOST_TEST(track::covariance_index(track::T, track::T) == 20u);
  BOOST_CHECK_THROW(track::covariance_index(track::state_size, track::X), std::out_of_range);
  BOOST_CHECK_THROW(track::covariance_index(track::X, track::state_size), std::out_of_range);
}

// The layout of the state is part of the file format (see the comment of track::state_index): these values are the
// ones written to file, and change only with a new format.
BOOST_AUTO_TEST_CASE(state_layout_of_the_file_format) {
  BOOST_TEST(track::X == 0u);
  BOOST_TEST(track::Y == 1u);
  BOOST_TEST(track::TX == 2u);
  BOOST_TEST(track::TY == 3u);
  BOOST_TEST(track::QOP == 4u);
  BOOST_TEST(track::T == 5u);
  BOOST_TEST(track::state_size == 6u);
  BOOST_TEST(track::covariance_size == 21u);
}

BOOST_AUTO_TEST_CASE(set_and_get_covariance_elements) {
  track::site s;
  for (std::size_t i = 0; i < track::state_size; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      s.set_cov(i, j, 10. * i + j);
    }
  }
  for (std::size_t i = 0; i < track::state_size; ++i) {
    for (std::size_t j = 0; j < track::state_size; ++j) {
      BOOST_TEST(s.cov(i, j) == 10. * std::max(i, j) + std::min(i, j));
    }
  }
}

BOOST_AUTO_TEST_CASE(default_track_is_not_fitted) {
  track t;
  BOOST_TEST((t.status == track::fit_status::not_fitted));
  BOOST_TEST(!t.fitted());
  BOOST_TEST(t.fit_hypothesis == 0); // not a valid hypothesis: set by whoever makes the track
  BOOST_TEST((t.direction == track::fit_direction::along_motion));
  BOOST_TEST(t.z_direction == +1);
  BOOST_TEST(std::isnan(t.chi2));
  BOOST_TEST(std::isnan(t.ndf));
  track::site s;
  for (double x : s.state) {
    BOOST_TEST(std::isnan(x));
  }
  for (double x : s.covariance) {
    BOOST_TEST(std::isnan(x));
  }
  track::hit_on_track h;
  BOOST_TEST(h.hit.get() == std::numeric_limits<std::size_t>::max()); // unset key
  BOOST_TEST(std::isnan(h.drift_radius));
  BOOST_TEST(std::isnan(h.weight));
  BOOST_TEST(std::isnan(h.residual));
  BOOST_TEST(std::isnan(h.pull));
}

namespace {

  /// A fitted muon track of two sites, with its own summary and the one of a proton fit
  track fitted_track() {
    track t;
    t.fit_hypothesis = 13;
    t.status         = track::fit_status::ok;
    t.chi2           = 3.5;
    t.ndf            = 4.;
    for (double z : {100., 200.}) {
      track::site s;
      s.z = z;
      for (std::size_t i = 0; i < track::state_size; ++i) {
        s.state[i] = 0.1 * (i + 1) + z;
        for (std::size_t j = 0; j <= i; ++j) {
          s.set_cov(i, j, i == j ? 0.01 * (i + 1) : 0.001);
        }
      }
      s.hits.resize(2);
      t.sites.push_back(s);
    }
    track::hypothesis_fit own;
    own.hypothesis = 13;
    own.status     = track::fit_status::ok;
    own.chi2       = t.chi2;
    own.ndf        = t.ndf;
    own.qop        = t.sites.front().state[track::QOP];
    own.qop_sigma  = std::sqrt(t.sites.front().cov(track::QOP, track::QOP));
    track::hypothesis_fit proton;
    proton.hypothesis = 2212;
    proton.status     = track::fit_status::ok;
    proton.chi2       = 9.;
    proton.ndf        = 4.;
    proton.qop        = 1e-3;
    proton.qop_sigma  = 1e-4;
    t.hypotheses      = {own, proton};
    return t;
  }

} // namespace

BOOST_AUTO_TEST_CASE(valid_fitted_track_and_find_hypothesis) {
  auto const t = fitted_track();
  BOOST_CHECK_NO_THROW(t.validate());
  BOOST_TEST(t.find_hypothesis(13) == &t.hypotheses[0]);
  BOOST_TEST(t.find_hypothesis(2212) == &t.hypotheses[1]);
  BOOST_TEST(t.find_hypothesis(211) == nullptr);
  BOOST_TEST(t.find_hypothesis(-13) == nullptr); // codes are stored without sign
}

BOOST_AUTO_TEST_CASE(summary_defaults) {
  track::hypothesis_fit h;
  BOOST_TEST(h.hypothesis == 0);
  BOOST_TEST((h.status == track::fit_status::not_fitted));
  BOOST_TEST(h.status_reason.empty());
  BOOST_TEST((std::isnan(h.chi2) && std::isnan(h.ndf) && std::isnan(h.qop) && std::isnan(h.qop_sigma)));
}

BOOST_AUTO_TEST_CASE(fit_hypothesis_must_be_positive) {
  for (int bad : {0, -13}) {
    auto t           = fitted_track();
    t.fit_hypothesis = bad;
    BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  }
  auto t                     = fitted_track();
  t.hypotheses[1].hypothesis = -2212;
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  t.hypotheses[1].hypothesis = 0;
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(hypotheses_must_be_distinct) {
  auto t = fitted_track();
  t.hypotheses.push_back(t.hypotheses[1]);
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  t = fitted_track();
  t.hypotheses.push_back(t.hypotheses[0]); // two summaries of the fit hypothesis
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(fitted_track_needs_its_own_summary) {
  auto t = fitted_track();
  t.hypotheses.erase(t.hypotheses.begin());
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  t.hypotheses.clear();
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
}

// Each quantity of the own summary must agree with the track, bit for bit
BOOST_AUTO_TEST_CASE(own_summary_must_agree_with_the_track) {
  std::vector<void (*)(track&)> const changes = {
      [](track& t) { t.hypotheses[0].status = track::fit_status::propagation_failed; },
      [](track& t) { t.hypotheses[0].status_reason = "a reason"; },
      [](track& t) { t.hypotheses[0].chi2 = std::nextafter(t.chi2, 1e9); },
      [](track& t) { t.hypotheses[0].ndf = t.ndf + 1.; },
      [](track& t) { t.hypotheses[0].qop = t.sites.back().state[track::QOP]; }, // the last site, not the first
      [](track& t) { t.hypotheses[0].qop_sigma = t.sites.front().cov(track::QOP, track::QOP); }, // variance
      [](track& t) { t.sites.front().state[track::QOP] *= -1.; },
  };
  for (std::size_t k = 0; k < changes.size(); ++k) {
    auto t = fitted_track();
    changes[k](t);
    BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  }
}

BOOST_AUTO_TEST_CASE(failed_fits) {
  // A track whose fit failed: its summary has the status, the reason and NaN
  auto t   = fitted_track();
  t.status = track::fit_status::propagation_failed;
  t.status_reason = "pass 1: propagation to site 1 failed";
  t.chi2 = t.ndf = std::numeric_limits<double>::quiet_NaN();
  for (auto& s : t.sites) {
    s.state      = track::nan_state();
    s.covariance = track::nan_covariance();
  }
  t.hypotheses[0]            = track::hypothesis_fit{};
  t.hypotheses[0].hypothesis = 13;
  t.hypotheses[0].status     = t.status;
  t.hypotheses[0].status_reason = t.status_reason;
  BOOST_CHECK_NO_THROW(t.validate());
  // A failed summary with a number
  auto f              = t;
  f.hypotheses[0].qop = 1e-3;
  BOOST_CHECK_THROW(f.validate(), std::invalid_argument);
  f                      = fitted_track();
  f.hypotheses[1].status = track::fit_status::not_positive_definite;
  BOOST_CHECK_THROW(f.validate(), std::invalid_argument); // chi2 of a failed fit
  f.hypotheses[1].chi2 = f.hypotheses[1].ndf = f.hypotheses[1].qop = f.hypotheses[1].qop_sigma =
      std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK_NO_THROW(f.validate());
  // A summary is the outcome of a fit, never not_fitted
  f.hypotheses[1].status = track::fit_status::not_fitted;
  BOOST_CHECK_THROW(f.validate(), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(not_fitted_track) {
  // From the finder: no summary at all
  track t;
  t.fit_hypothesis = 211;
  t.sites.resize(3);
  BOOST_CHECK_NO_THROW(t.validate());
  // Summaries of other hypotheses are allowed, not one of its own hypothesis, whose fit is not there
  auto other = fitted_track().hypotheses[1];
  t.hypotheses.push_back(other);
  BOOST_CHECK_NO_THROW(t.validate());
  other.hypothesis = 211;
  t.hypotheses.push_back(other);
  BOOST_CHECK_THROW(t.validate(), std::invalid_argument);
  // The default track has no valid hypothesis
  BOOST_CHECK_THROW(track{}.validate(), std::invalid_argument);
}

// The hit that ROOT constructs before reading: no digit, NaN TDC and interval
BOOST_AUTO_TEST_CASE(default_constructed_hit_is_invalid) {
  sand::tracker::wire_hit const h;
  BOOST_TEST(h.digit() == std::numeric_limits<std::size_t>::max());
  BOOST_TEST(std::isnan(h.tdc()));
  BOOST_TEST(std::isnan(h.crossing_interval().earliest()));
  BOOST_TEST(std::isnan(h.crossing_interval().best()));
  BOOST_TEST(std::isnan(h.crossing_interval().latest()));
}

FIX_TEST_EXIT
