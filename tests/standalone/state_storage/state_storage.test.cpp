#define BOOST_TEST_MODULE tracker_state_storage
#include <boost/test/included/unit_test.hpp>

#include "stored_states.h"

#include <test_helpers.hpp>

#include <streamers/root/tree_streamer.hpp>

#include <ufw/config.hpp>

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <string>
#include <utility>
#include <vector>

/**
 * @file state_storage.test.cpp
 * @brief sand::tracker::state in a ROOT file: a collection of objects that contain a state is written and read back by
 * sand::root::tree_streamer, the streamer of the products of the reconstruction, and compared bit for bit.
 */

namespace {

  using sand::test::stored_state;
  using sand::test::stored_states;
  using sand::tracker::state;

  constexpr char s_name[] = "states";

  std::uint64_t bits(double value) {
    std::uint64_t pattern = 0;
    std::memcpy(&pattern, &value, sizeof(pattern));
    return pattern;
  }

  /// A state with a different value, without a short decimal form, in every element.
  state make_state(int seed) {
    state s;
    s.z         = seed + 1. / 3.;
    s.motion    = seed % 2 == 0 ? sand::tracker::z_direction::downstream : sand::tracker::z_direction::upstream;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      s.par[i] = (seed + 1) * (i + 1) / 7.;
      for (unsigned int j = 0; j <= i; ++j) {
        s.cov(i, j) = (seed + 1) / (11. + 10. * i + j);
      }
    }
    return s;
  }

  std::vector<stored_state> make_objects(int first, int size) {
    std::vector<stored_state> objects;
    for (int i = first; i < first + size; ++i) {
      objects.push_back({i, make_state(i)});
    }
    return objects;
  }

  void check_equal(const state& read, const state& written) {
    BOOST_CHECK_EQUAL(bits(read.z), bits(written.z));
    BOOST_CHECK(read.motion == written.motion);
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      BOOST_CHECK_EQUAL(bits(read.par[i]), bits(written.par[i]));
      for (unsigned int j = 0; j < state::s_dim; ++j) {
        BOOST_CHECK_EQUAL(bits(read.cov(i, j)), bits(written.cov(i, j)));
      }
    }
  }

  void open(sand::root::tree_streamer& streamer, const std::filesystem::path& file, ufw::op_type operation,
            stored_states& collection) {
    streamer.configure(ufw::config::parse(R"({"uri": ")" + file.string() + R"(", "tree": "vars"})"), operation);
    streamer.prepare(s_name, "sand::test::stored_states");
    streamer.attach(collection, s_name);
  }

} // namespace

BOOST_AUTO_TEST_CASE(collection_round_trip) {
  auto const file = std::filesystem::current_path() / "tracker_state_storage.root";
  // Two contexts of different sizes, with a value that is not a number and a negative zero
  auto first                             = make_objects(0, 3);
  auto const second                      = make_objects(3, 5);
  first[1].state.cov(state::T, state::X) = std::numeric_limits<double>::quiet_NaN();
  first[2].state.par[state::QOP]         = -0.;
  {
    sand::root::tree_streamer writer;
    stored_states buffer;
    open(writer, file, ufw::op_type::wo, buffer);
    buffer.assign(first.begin(), first.end());
    writer.write(0);
    buffer.assign(second.begin(), second.end());
    writer.write(1);
  }

  sand::root::tree_streamer reader;
  stored_states buffer;
  open(reader, file, ufw::op_type::ro, buffer);
  for (auto const& [context, written] : {std::pair{0, first}, std::pair{1, second}}) {
    reader.read(context);
    BOOST_REQUIRE_EQUAL(buffer.size(), written.size());
    for (std::size_t i = 0; i < written.size(); ++i) {
      BOOST_CHECK_EQUAL(buffer[i].id, written[i].id);
      check_equal(buffer[i].state, written[i].state);
    }
  }
}

FIX_TEST_EXIT
