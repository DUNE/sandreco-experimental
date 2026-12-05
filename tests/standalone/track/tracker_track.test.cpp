#define BOOST_TEST_MODULE tracker_track
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <tracker/track.h>

#include <cmath>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <set>
#include <stdexcept>

// sand::tracker::track without the Kalman library: the compact covariance and the content of a track that is not
// fitted. The conversions from and to the Kalman track are tested in tests/standalone/kalman_engine.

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

FIX_TEST_EXIT
