#pragma once

#include <common/data.h>
#include <tracker/state.h>

namespace sand::test {

  /// An object that contains a state, as the products of the reconstruction will
  struct stored_state {
    int id{0};
    sand::tracker::state state;
  };

  /// Collection of a context, written and read by sand::root::tree_streamer
  struct stored_states : public sand::spill_data_collection<stored_state> {};

} // namespace sand::test

UFW_REGISTER_TYPE_NAME(sand::test::stored_states, "sand::test::stored_states")
