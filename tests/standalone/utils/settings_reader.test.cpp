#define BOOST_TEST_MODULE settings_reader
#include <boost/test/included/unit_test.hpp>

#include <common/version.h>

#include <test_helpers.hpp>

#include <common/utils/settings_reader.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// The strict reading of common/utils/settings_reader.h: missing keys and groups on a dotted path, the JSON type of
// each reader (the values that ufw::json::get() would convert silently among them), and the messages, which name the
// owner and the full path.

namespace {

  namespace su              = sand::utils;
  constexpr const char* who = "sand::test::owner";

  /// The message of the std::invalid_argument thrown by f, empty if it throws nothing
  template <typename F>
  std::string error_of(F f) {
    try {
      f();
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return {};
  }

  /// The configuration of the tests
  ufw::json scenario() {
    return ufw::json::parse(R"({
      "x" : 2.5, "n" : 3, "flag" : true, "name" : "abc", "list" : [1, 2.5], "codes" : [13, -211],
      "group" : { "inner" : { "value" : 7 } }, "mode" : "along"
    })");
  }

  enum class mode { along, against };

} // namespace

BOOST_AUTO_TEST_CASE(values_are_read) {
  auto const cfg = scenario();
  BOOST_TEST(su::number(cfg, who, "x") == 2.5);
  BOOST_TEST(su::number(cfg, who, "n") == 3.);
  BOOST_TEST(su::integer<int>(cfg, who, "n") == 3);
  BOOST_TEST(su::integer<std::size_t>(cfg, who, "group.inner.value") == 7u);
  BOOST_TEST(su::boolean(cfg, who, "flag"));
  BOOST_TEST(su::text(cfg, who, "name") == "abc");
  BOOST_TEST((su::numbers(cfg, who, "list") == std::vector<double>{1., 2.5}));
  BOOST_TEST((su::integers<int>(cfg, who, "codes") == std::vector<int>{13, -211}));
  BOOST_TEST((su::choice<mode>(cfg, who, "mode", {{"along", mode::along}, {"against", mode::against}}) == mode::along));
  BOOST_TEST(su::numbers(ufw::json::parse(R"({"e" : []})"), who, "e").empty());
}

BOOST_AUTO_TEST_CASE(missing_keys) {
  auto const cfg = scenario();
  BOOST_TEST(error_of([&] { su::number(cfg, who, "y"); }) == "sand::test::owner: missing required key 'y'.");
  BOOST_TEST(error_of([&] { su::integer<int>(cfg, who, "group.inner.other"); })
             == "sand::test::owner: missing required key 'group.inner.other'.");
  BOOST_TEST(error_of([&] { su::integer<int>(cfg, who, "nothing.inner"); })
             == "sand::test::owner: missing required key 'nothing.inner'.");
}

BOOST_AUTO_TEST_CASE(groups_must_be_objects) {
  auto const cfg = scenario();
  BOOST_TEST(error_of([&] { su::number(cfg, who, "x.y"); })
             == "sand::test::owner: 'x' must be an object of keys, got 2.5.");
  BOOST_TEST(error_of([&] { su::number(cfg, who, "group.inner.value.z"); })
             == "sand::test::owner: 'group.inner.value' must be an object of keys, got 7.");
  BOOST_TEST(error_of([] { su::number(ufw::json::parse("[1]"), who, "x"); })
             == "sand::test::owner: 'the configuration' must be an object of keys, got [1].");
}

BOOST_AUTO_TEST_CASE(numbers_reject_other_types) {
  for (auto const* v : {"true", "\"3\"", "null", "[1]", "{}"}) {
    BOOST_TEST_CONTEXT(v) {
      ufw::json cfg{{"a", ufw::json::parse(v)}};
      BOOST_TEST(error_of([&] { su::number(cfg, who, "a"); })
                 == std::string("sand::test::owner: 'a' must be a number, got ") + v + ".");
    }
  }
}

BOOST_AUTO_TEST_CASE(integers_are_not_converted) {
  // ufw::json::get<int>() gives 2, 1, INT_MIN and 1 for the first four; get<std::size_t>() wraps -1
  for (auto const* v : {"2.7", "true", "1e10", "4294967297", "2147483648", "-2147483649", "\"1\"", "null"}) {
    BOOST_TEST_CONTEXT(v) {
      ufw::json cfg{{"a", ufw::json::parse(v)}};
      BOOST_TEST(error_of([&] { su::integer<int>(cfg, who, "a"); })
                 == std::string("sand::test::owner: 'a' must be an integer in [-2147483648, 2147483647], got ")
                        + cfg["a"].dump() + ".");
    }
  }
  for (auto const* v : {"-1", "2.7", "true", "18446744073709551615", "9223372036854775808"}) {
    BOOST_TEST_CONTEXT(v) {
      ufw::json cfg{{"a", ufw::json::parse(v)}};
      BOOST_TEST(error_of([&] { su::integer<std::size_t>(cfg, who, "a"); })
                 == std::string("sand::test::owner: 'a' must be an integer in [0, 9223372036854775807], got ") + v
                        + ".");
    }
  }
  // The bounds themselves
  ufw::json const cfg{{"min", std::numeric_limits<int>::min()},
                      {"max", std::numeric_limits<int>::max()},
                      {"top", std::numeric_limits<long long>::max()},
                      {"zero", 0}};
  BOOST_TEST(su::integer<int>(cfg, who, "min") == std::numeric_limits<int>::min());
  BOOST_TEST(su::integer<int>(cfg, who, "max") == std::numeric_limits<int>::max());
  BOOST_TEST(su::integer<std::size_t>(cfg, who, "top")
             == static_cast<std::size_t>(std::numeric_limits<long long>::max()));
  BOOST_TEST(su::integer<std::size_t>(cfg, who, "zero") == 0u);
  BOOST_TEST(su::integer<long long>(cfg, who, "top") == std::numeric_limits<long long>::max());
}

BOOST_AUTO_TEST_CASE(booleans_and_strings) {
  ufw::json const cfg{{"one", 1}, {"text", "true"}, {"number", 3}};
  BOOST_TEST(error_of([&] { su::boolean(cfg, who, "one"); })
             == "sand::test::owner: 'one' must be true or false, got 1.");
  BOOST_TEST(error_of([&] { su::boolean(cfg, who, "text"); })
             == "sand::test::owner: 'text' must be true or false, got \"true\".");
  BOOST_TEST(error_of([&] { su::text(cfg, who, "number"); }) == "sand::test::owner: 'number' must be a string, got 3.");
}

BOOST_AUTO_TEST_CASE(arrays) {
  auto const cfg =
      ufw::json::parse(R"({ "mixed" : [1, "2"], "scalar" : 1, "floats" : [1, 2.5], "big" : [1, 4294967297] })");
  BOOST_TEST(error_of([&] { su::numbers(cfg, who, "mixed"); })
             == "sand::test::owner: 'mixed' must be an array of numbers, got [1,\"2\"].");
  BOOST_TEST(error_of([&] { su::numbers(cfg, who, "scalar"); })
             == "sand::test::owner: 'scalar' must be an array of numbers, got 1.");
  BOOST_TEST(error_of([&] { su::integers<int>(cfg, who, "scalar"); })
             == "sand::test::owner: 'scalar' must be an array of integers, got 1.");
  // The element is named; get<std::vector<int>>() would give {1, 2} and {1, 1}
  BOOST_TEST(error_of([&] { su::integers<int>(cfg, who, "floats"); })
             == "sand::test::owner: 'floats[1]' must be an integer in [-2147483648, 2147483647], got 2.5.");
  BOOST_TEST(error_of([&] { su::integers<int>(cfg, who, "big"); })
             == "sand::test::owner: 'big[1]' must be an integer in [-2147483648, 2147483647], got 4294967297.");
}

BOOST_AUTO_TEST_CASE(choices) {
  auto const read = [](const ufw::json& v) {
    return su::choice<mode>(ufw::json{{"m", v}}, who, "m", {{"along", mode::along}, {"against", mode::against}});
  };
  BOOST_TEST((read("against") == mode::against));
  for (auto const& v : {ufw::json("Along"), ufw::json(0), ufw::json(nullptr)}) {
    BOOST_TEST(error_of([&] { read(v); })
               == "sand::test::owner: 'm' must be one of \"along\", \"against\", got " + v.dump() + ".");
  }
}

BOOST_AUTO_TEST_CASE(unknown_keys) {
  auto const cfg = ufw::json::parse(R"({ "a" : 1, "b" : 2 })");
  BOOST_CHECK_NO_THROW(su::known_keys(cfg, who, {"a", "b", "c"}));
  BOOST_TEST(error_of([&] { su::known_keys(cfg, who, {"a"}); }) == "sand::test::owner: unknown key 'b'.");
  BOOST_TEST(error_of([&] { su::known_keys(ufw::json(1), who, {"a"}); })
             == "sand::test::owner: the configuration must be an object, got 1.");
}

BOOST_AUTO_TEST_CASE(check_throws_the_problem) {
  BOOST_CHECK_NO_THROW(su::check(who, std::nullopt));
  BOOST_TEST(error_of([] { su::check(who, std::string("'k' must be positive.")); })
             == "sand::test::owner: 'k' must be positive.");
}

FIX_TEST_EXIT
