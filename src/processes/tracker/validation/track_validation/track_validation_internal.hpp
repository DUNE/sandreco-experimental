#pragma once

#include <tracker/state.h>

/**
 * @file track_validation_internal.hpp
 * @brief What the source files of the module sand::tracker::track_validation share: internal to the module, not
 *        installed.
 */

namespace sand::tracker::track_validation_internal {

  /// The names of the parameters of the state, in the order of sand::tracker::state::component, for the names of
  /// the histograms, of the branches and of the keys of the summary
  inline constexpr const char* s_pull_names[sand::tracker::state::s_dim] = {"x", "y", "tx", "ty", "qop", "t"};

} // namespace sand::tracker::track_validation_internal
