#define BOOST_TEST_MODULE hypothesis
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <kalman_engine/kalman_bridge/hypothesis.hpp>

// sand::tracker::kalman::is_electron(): electrons and positrons, with or without sign, and nothing else. The
// hypotheses of the PDG codes, which need the particle table of a job, are checked by tests/framework/042.

BOOST_AUTO_TEST_CASE(electrons_and_positrons_only) {
  using sand::tracker::kalman::is_electron;
  BOOST_TEST(is_electron(11));
  BOOST_TEST(is_electron(-11));
  for (int pdg : {0, 1, -1, 12, -12, 13, -13, 22, 111, 211, -211, 2212, 1000010020}) {
    BOOST_TEST(!is_electron(pdg), "PDG code " << pdg);
  }
}

FIX_TEST_EXIT
