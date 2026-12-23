#pragma once

#include <tracker/track.h>

/**
 * @file seed_validation_internal.hpp
 * @brief What the source files of the module sand::tracker::seed_validation share: internal to the module, not
 *        installed.
 */

namespace sand::tracker::seed_validation_internal {

  /// The names of the parameters of the state, in the order of sand::tracker::track::state_index, for the names of
  /// the branches and of the keys of the summary
  inline constexpr const char* s_par_names[sand::tracker::track::state_size] = {"x", "y", "tx", "ty", "qop", "t"};

} // namespace sand::tracker::seed_validation_internal
