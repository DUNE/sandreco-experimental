#define BOOST_TEST_MODULE settings_checks
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <common/utils/settings_checks.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>

// The values of a setting that is not set and the range checks of common/utils/settings_checks.h: every bound, NaN,
// the infinities, the sentinels and the messages.

namespace {

  namespace su             = sand::utils;
  constexpr double inf     = std::numeric_limits<double>::infinity();
  constexpr int int_max    = std::numeric_limits<int>::max();
  constexpr double s_nan   = su::s_nan;
  constexpr auto unset_int = su::s_unset_int;

  /// Whether a check passed
  bool passes(const std::optional<std::string>& p) { return !p.has_value(); }

} // namespace

BOOST_AUTO_TEST_CASE(sentinels_fail_every_range) {
  BOOST_TEST(std::isnan(su::s_nan));
  BOOST_TEST(!passes(su::number("k", s_nan, 0., true)));
  BOOST_TEST(!passes(su::number("k", s_nan, -inf, false, inf)));
  // Below the range of every integer setting (>= 0) and of every count setting (>= 1)
  BOOST_TEST(!passes(su::integer("k", unset_int, 0)));
  BOOST_TEST(!passes(su::integer("k", su::s_unset_count, std::size_t{1})));
}

BOOST_AUTO_TEST_CASE(number_lower_bound) {
  // Exclusive
  BOOST_TEST(!passes(su::number("k", 0., 0., false)));
  BOOST_TEST(passes(su::number("k", 1e-300, 0., false)));
  // Inclusive
  BOOST_TEST(passes(su::number("k", 0., 0., true)));
  BOOST_TEST(!passes(su::number("k", -1e-300, 0., true)));
}

BOOST_AUTO_TEST_CASE(number_upper_bound) {
  // Inclusive (the default)
  BOOST_TEST(passes(su::number("k", 1., 0., false, 1.)));
  BOOST_TEST(!passes(su::number("k", std::nextafter(1., 2.), 0., false, 1.)));
  // Exclusive
  BOOST_TEST(!passes(su::number("k", 1., 0., true, 1., false)));
  BOOST_TEST(passes(su::number("k", std::nextafter(1., 0.), 0., true, 1., false)));
}

BOOST_AUTO_TEST_CASE(number_must_be_finite) {
  BOOST_TEST(!passes(su::number("k", inf, 0., true)));
  BOOST_TEST(!passes(su::number("k", -inf, -inf, true)));
  BOOST_TEST(passes(su::number("k", 1e308, 0., true)));
}

BOOST_AUTO_TEST_CASE(number_messages) {
  BOOST_TEST(*su::number("a.b", -1., 0., false) == "'a.b' must be a finite number > 0, got -1.");
  BOOST_TEST(*su::number("a.b", 2., 0., true, 1.) == "'a.b' must be a finite number >= 0 and <= 1, got 2.");
  BOOST_TEST(*su::number("a.b", 1., 0., true, 1., false) == "'a.b' must be a finite number >= 0 and < 1, got 1.");
  BOOST_TEST(*su::number("a.b", s_nan, 0., false) == "'a.b' must be a finite number > 0, got nan.");
}

BOOST_AUTO_TEST_CASE(integer_bounds) {
  BOOST_TEST(passes(su::integer("k", 0, 0)));
  BOOST_TEST(!passes(su::integer("k", -1, 0)));
  BOOST_TEST(passes(su::integer("k", int_max, 0)));
  BOOST_TEST(passes(su::integer("k", 5, 1, 5)));
  BOOST_TEST(!passes(su::integer("k", 6, 1, 5)));
  // A count: the upper bound INT_MAX by default, compared without conversion
  BOOST_TEST(passes(su::integer("k", std::size_t{7}, 7)));
  BOOST_TEST(!passes(su::integer("k", std::size_t{6}, 7)));
  BOOST_TEST(!passes(su::integer("k", static_cast<std::size_t>(int_max) + 1, 7)));
  BOOST_TEST(!passes(su::integer("k", std::numeric_limits<std::size_t>::max(), 7)));
}

BOOST_AUTO_TEST_CASE(integer_messages) {
  BOOST_TEST(*su::integer("fit.max_iterations", 0, 1)
             == "'fit.max_iterations' must be an integer in [1, 2147483647], got 0.");
  BOOST_TEST(*su::integer("min_wires", std::size_t{6}, 7, 9) == "'min_wires' must be an integer in [7, 9], got 6.");
}

BOOST_AUTO_TEST_CASE(first_problem) {
  BOOST_TEST(passes(su::first({})));
  BOOST_TEST(passes(su::first({std::nullopt, std::nullopt})));
  auto const p = su::first({std::nullopt, std::string("second"), std::string("third")});
  BOOST_TEST(*p == "second");
}

FIX_TEST_EXIT
