#pragma once

// common/version.h must precede the ufw headers
#include <common/version.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>

/**
 * @file truth_comparison_context.hpp
 * @brief A ufw context for the standalone tests of the validation modules: the global
 *        sand::tracker::validation::truth_comparison with min_purity 0.5, the value of the studies of issues 181 to
 *        190. One context per test program, made at the first call: a global has one configuration per program, so the
 *        errors of its configuration are tested on the class (validation_truth_comparison).
 */

namespace sand::test {

  /// Make the context once and return it; ufw::context::current() is then this context
  inline ufw::context& truth_comparison_context() {
    static ufw::context ctx;
    static bool const initialized = [] {
      ctx.init(ufw::json{{"globals", {{"sand::tracker::validation::truth_comparison", {{"min_purity", 0.5}}}}},
                         {"contexts", {{"keys", 1}}}});
      ctx.before_run();
      return true;
    }();
    (void)initialized;
    return ctx;
  }

} // namespace sand::test
