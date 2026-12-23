#define BOOST_TEST_MODULE tracker_seed_builder_config
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>
#include <tracker_test_context.hpp>

#include <seeding/seed_builder.hpp>
#include <seeding/triplet_seeding.hpp>

#include <ufw/config.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

// The configuration of the global sand::tracker::seeding::seed_builder: valid configurations are accepted; a missing
// key, a value of the wrong type and invalid values (the limits of the ranges) are rejected with std::invalid_argument,
// whose message names the builder and the key. The values read are checked by the seeds of the framework tests 512 and
// 513. The construction needs a context with sand::geoinfo (the tracker and the field); a sand::geoinfo without a
// field is tracker_seed_builder_no_field.

namespace {

  using sand::tracker::seeding::seed_builder;

  /// The configuration of the test: that of the context of tracker_test_context.hpp
  ufw::json scenario() { return sand::test::tracker_seed_builder_config(); }

  /// The JSON pointer of a dotted path ("points.max_chi2" -> "/points/max_chi2")
  ufw::json::json_pointer pointer(std::string path) {
    std::replace(path.begin(), path.end(), '.', '/');
    return ufw::json::json_pointer("/" + path);
  }

  /// cfg with the key at the dotted path set to value
  ufw::json with(ufw::json cfg, const std::string& path, const ufw::json& value) {
    cfg[pointer(path)] = value;
    return cfg;
  }

  /// cfg without the key at the dotted path
  ufw::json without(ufw::json cfg, const std::string& path) {
    auto const ptr = pointer(path);
    cfg[ptr.parent_pointer()].erase(ptr.back());
    return cfg;
  }

  /// A new seed_builder configured with cfg; it throws if the configuration is rejected
  void configure(const ufw::json& cfg) {
    sand::test::tracker_context();
    seed_builder const b{ufw::config(cfg)};
  }

  /// The message of the std::invalid_argument of the configuration cfg, empty if it is accepted
  std::string error_of(const ufw::json& cfg) {
    try {
      configure(cfg);
    } catch (const std::invalid_argument& e) {
      BOOST_TEST_MESSAGE(e.what());
      return e.what();
    }
    return {};
  }

  /// The scenario with the key at path set to value is rejected
  bool rejected(const std::string& path, const ufw::json& value) {
    return !error_of(with(scenario(), path, value)).empty();
  }

  /// Every key of the builder, with a value of its type out of its range
  struct key_case {
    const char* path;  ///< The dotted path
    ufw::json invalid; ///< A value out of the range
  };
  key_case const s_keys[] = {{"points.max_chi2", 0.},
                             {"points.min_crossing", 1.5},
                             {"triplets.max_gap", -1},
                             {"triplets.max_slope", 0.},
                             {"triplets.max_line_chi2", 0.},
                             {"bending_frame.min_sin", 0.},
                             {"fit.max_iterations", 0},
                             {"fit.convergence", 0.},
                             {"fit.prior_position", 0.},
                             {"fit.prior_slope", 0.},
                             {"fit.prior_qop", 0.},
                             {"fit.start_offsets", ufw::json::array()},
                             {"fit.ambiguity_chi2", -1.},
                             {"min_wires", 6},
                             {"max_chi2_ndf", 0.},
                             {"min_momentum", 0.},
                             {"window_tolerance", -1.},
                             {"covariance.sigma_x", 0.},
                             {"covariance.sigma_y", 0.},
                             {"covariance.sigma_tx", 0.},
                             {"covariance.sigma_ty", 0.},
                             {"covariance.sigma_qop_relative", 0.},
                             {"covariance.sigma_qop_min", 0.}};

  bool contains(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

  constexpr const char* s_owner = "sand::tracker::seeding::seed_builder";

} // namespace

BOOST_AUTO_TEST_CASE(scenario_is_accepted) { BOOST_CHECK_NO_THROW(configure(scenario())); }

BOOST_AUTO_TEST_CASE(other_values_are_accepted) {
  auto cfg = scenario();
  cfg      = with(cfg, "triplets.max_gap", 2);
  cfg      = with(cfg, "fit.start_offsets", {0., 3., -3., 6.});
  cfg      = with(cfg, "min_wires", 8);
  cfg      = with(cfg, "window_tolerance", 0.);
  cfg      = with(cfg, "unique_points", false);
  cfg      = with(cfg, "covariance.sigma_qop_min", 2e-4);
  BOOST_CHECK_NO_THROW(configure(cfg));
}

BOOST_AUTO_TEST_CASE(missing_keys_are_rejected) {
  BOOST_CHECK_THROW(configure(without(scenario(), "points.max_chi2")), std::invalid_argument);
  BOOST_CHECK_THROW(configure(without(scenario(), "covariance")), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::object()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(ufw::json::array()), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(scenario(), "points", 9.)), std::invalid_argument);
  BOOST_CHECK_THROW(configure(with(scenario(), "covariance", ufw::json::array())), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(each_key_missing_wrong_type_out_of_range) {
  for (auto const& k : s_keys) {
    BOOST_TEST_CONTEXT(k.path) {
      auto const missing = error_of(without(scenario(), k.path));
      BOOST_TEST(contains(missing, s_owner));
      BOOST_TEST(contains(missing, std::string("missing required key '") + k.path + "'"));
      auto const type = error_of(with(scenario(), k.path, "1"));
      BOOST_TEST(contains(type, s_owner));
      BOOST_TEST(contains(type, std::string("'") + k.path + "'"));
      auto const range = error_of(with(scenario(), k.path, k.invalid));
      BOOST_TEST(contains(range, s_owner));
      BOOST_TEST(contains(range, std::string("'") + k.path + "'"));
    }
  }
  // The boolean has no range
  BOOST_TEST(contains(error_of(without(scenario(), "unique_points")), "missing required key 'unique_points'"));
  BOOST_TEST(contains(error_of(with(scenario(), "unique_points", 1)), "'unique_points' must be true or false"));
}

BOOST_AUTO_TEST_CASE(integers_are_not_converted) {
  // ufw::json::get() would read 7.5 as 7, true as 1 and -1 as a huge count
  BOOST_TEST(rejected("min_wires", 7.5));
  BOOST_TEST(rejected("min_wires", true));
  BOOST_TEST(rejected("min_wires", -1));
  BOOST_TEST(rejected("fit.max_iterations", 4294967297LL));
  BOOST_TEST(rejected("triplets.max_gap", 1.5));
}

BOOST_AUTO_TEST_CASE(invalid_values_are_rejected) {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();
  BOOST_TEST(rejected("points.max_chi2", 0.));
  BOOST_TEST(rejected("points.max_chi2", nan));
  BOOST_TEST(rejected("points.min_crossing", 1.5));
  BOOST_TEST(rejected("points.min_crossing", "0.05"));
  BOOST_TEST(rejected("triplets.max_gap", -1));
  BOOST_TEST(rejected("triplets.max_gap", 1.0));
  BOOST_TEST(rejected("triplets.max_slope", -1.));
  BOOST_TEST(rejected("triplets.max_line_chi2", inf));
  BOOST_TEST(rejected("bending_frame.min_sin", 0.));
  BOOST_TEST(rejected("bending_frame.min_sin", std::nextafter(1., 2.)));
  BOOST_TEST(!rejected("bending_frame.min_sin", 1.));
  BOOST_TEST(rejected("fit.max_iterations", 0));
  // An integer key must fit in an int
  BOOST_TEST(rejected("fit.max_iterations", 1LL + std::numeric_limits<int>::max()));
  BOOST_TEST(rejected("fit.convergence", 0.));
  BOOST_TEST(rejected("fit.prior_qop", -0.01));
  BOOST_TEST(rejected("fit.start_offsets", ufw::json::array()));
  BOOST_TEST(rejected("fit.start_offsets", 4.));
  BOOST_TEST(rejected("fit.start_offsets", {0., "4"}));
  BOOST_TEST(rejected("fit.start_offsets", {0., inf}));
  BOOST_TEST(rejected("fit.ambiguity_chi2", -1.));
  // min_wires: at least 6 parameters + 1, for ndf >= 1 in seeding::seed_quality()
  BOOST_TEST(rejected("min_wires", 6));
  BOOST_TEST(!rejected("min_wires", 7));
  BOOST_TEST(rejected("max_chi2_ndf", 0.));
  BOOST_TEST(rejected("min_momentum", 0.));
  BOOST_TEST(rejected("window_tolerance", -1.));
  BOOST_TEST(rejected("unique_points", 1));
  for (std::string const key : {"sigma_x", "sigma_y", "sigma_tx", "sigma_ty"}) {
    BOOST_TEST_INFO(key);
    BOOST_TEST(rejected("covariance." + key, 0.));
    BOOST_TEST(rejected("covariance." + key, -0.1));
    BOOST_TEST(rejected("covariance." + key, nan));
    BOOST_TEST(rejected("covariance." + key, inf));
    BOOST_TEST(rejected("covariance." + key, "1"));
  }
  BOOST_TEST(rejected("covariance.sigma_qop_relative", inf));
  BOOST_TEST(rejected("covariance.sigma_qop_min", nan));
}

BOOST_AUTO_TEST_CASE(settings_not_set_fail_the_check) {
  // Settings start not set: the check that the builder runs on its configuration rejects them
  BOOST_TEST(sand::tracker::seeding::triplets::check(sand::tracker::seeding::triplets::triplet_settings{}).has_value());
}

FIX_TEST_EXIT
