#define BOOST_TEST_MODULE daf_toy_study
#include <boost/test/included/unit_test.hpp>

#include "kalman_daf_toy.hpp"
#include "kalman_test_helpers.hpp"
#include <kalman_engine/kalman/daf.hpp>
#include <kalman_engine/kalman/material.hpp>
#include <kalman_engine/kalman/track.hpp>

#include <magnetic_field/uniform_field.hpp>

#include <limits>
#include <random>
#include <sstream>

// Manual study of the deterministic annealing filter on the toy of kalman_daf (kalman_daf_toy.hpp). It gives the
// numbers of docs/kalman/validation.md, section "Deterministic annealing filter on toy tracks", that the test does
// not: 1000 forward tracks, the chi2/ndf with and without the final pass on 1000 tracks, the seed table and the
// variants of the settings. It checks nothing and is not run by ctest: it takes several minutes in a Debug build. It is
// built with the tests, so that it follows the library.
// Run it by hand:
//
//   build/tests/standalone/kalman/daf_toy_study --log_level=message
//
// The ctest samples of section 5.4 are printed by kalman_daf with --log_level=message.

using namespace sand::tracker::kalman;
using sand::tracker::state;
using namespace sand::tracker::kalman::test;

namespace {
  /// run_sample_with() with the seed widths sg
  daf_stats run_seeded(int n, unsigned int rng_seed, const seed_sigma& sg, const daf_config& cfg,
                       bool true_side_only = false) {
    return run_sample_with(
        +1, 0., n, rng_seed, cfg, [&sg](const state& truth, std::mt19937& rng) { return make_seed(truth, sg, rng); },
        true_side_only);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(study)

// The forward sample of kalman_daf (same random seed), with 1000 tracks
BOOST_AUTO_TEST_CASE(forward_1000) { run_sample(+1, 0., 1000, 2024).print("forward, 1000 tracks"); }

// final_pass_chi2 of kalman_daf (same random seed), with 1000 tracks
BOOST_AUTO_TEST_CASE(final_pass_1000) {
  sand::uniform_field const bf(sand::dir_3d(B, 0., 0.));
  sand::material_map const mb(toy_layers());
  std::mt19937 rng(6066);
  moments with_final, without_final, diffuse_seed, smoothed;
  daf_config cfg             = standard_daf();
  cfg.chi2_cut               = std::numeric_limits<double>::infinity(); // weights 1
  daf_config no_final        = cfg;
  no_final.final_prior_scale = 1.;
  for (int k = 0; k < 1000; ++k) {
    auto const hits  = make_track(random_start(+1, rng), bf, mb, rng);
    auto const sites = known_side_sites(hits);
    auto const prior = make_prior(hits.front().truth, rng);
    auto const fa    = fit_sites(prior, sites, bf, mb, cfg);
    auto const fb    = fit_sites(prior, sites, bf, mb, no_final);
    auto const fc    = fit_sites(make_prior(hits.front().truth, rng, 1e4), sites, bf, mb, no_final);
    if (!(fa.ok() && fb.ok() && fc.ok())) {
      BOOST_TEST_MESSAGE("fit " << k << " failed: " << fa.outcome.reason << fb.outcome.reason << fc.outcome.reason);
      continue;
    }
    with_final.add(fa.fit.chi2 / fa.fit.ndf);
    without_final.add(fb.fit.chi2 / fb.fit.ndf);
    diffuse_seed.add(fc.fit.chi2 / fc.fit.ndf);
    smoothed.add(fa.fit.smoothed_chi2 / fa.fit.ndf);
  }
  BOOST_TEST_MESSAGE("final pass, 1000 tracks, true sides: chi2/ndf "
                     << with_final.mean() << " with, " << without_final.mean() << " without, diffuse seed "
                     << diffuse_seed.mean() << ", smoothed " << smoothed.mean() << " (" << with_final.n << " fits)");
}

// The seed table: 500 forward tracks per line
BOOST_AUTO_TEST_CASE(seed_table) {
  seed_sigma const lines[] = {{10., 0.05, 0.25, 20.}, {5., 0.05, 0.25, 10.}, {1., 0.01, 0.1, 10.},
                              {2., 0.02, 0.1, 5.},    {5., 0.05, 0.25, 2.},  {2., 0.02, 0.1, 2.},
                              {1., 0.01, 0.1, 2.},    {0.5, 0.005, 0.1, 1.}};
  unsigned int rng_seed    = 7000;
  for (auto const& l : lines) {
    std::ostringstream label;
    label << "seed table: sigma(x,y) " << l.xy << " mm, sigma(slopes) " << l.slope << ", sigma(t) " << l.t
          << " ns, sigma(q/p) " << 100 * l.qop_fraction << "%";
    run_seeded(500, rng_seed++, l, standard_daf()).print(label.str().c_str());
  }
}

// The variants of the settings: 500 forward tracks per line, the same tracks for each seed
BOOST_AUTO_TEST_CASE(variants) {
  seed_sigma const loose{5., 0.05, 0.25, 10.};
  seed_sigma const good{1., 0.01, 0.1, 2.};
  daf_config no_anneal       = standard_daf();
  no_anneal.anneal_variance  = false;
  daf_config prediction      = standard_daf();
  prediction.initial_weights = daf_initial_weights::prediction;
  daf_config single81        = standard_daf();
  single81.temperatures      = {81., 9., 4., 1., 1.};
  run_seeded(500, 8001, loose, standard_daf()).print("variant: standard, 5 mm 10 ns seed");
  run_seeded(500, 8001, loose, no_anneal).print("variant: no variance annealing, 5 mm 10 ns seed");
  run_seeded(500, 8001, loose, prediction).print("variant: prediction weights, 5 mm 10 ns seed");
  run_seeded(500, 8001, loose, single81).print("variant: one pass at 81, 5 mm 10 ns seed");
  run_seeded(500, 8002, good, standard_daf()).print("variant: standard, 1 mm 2 ns seed");
  run_seeded(500, 8002, good, no_anneal).print("variant: no variance annealing, 1 mm 2 ns seed");
  run_seeded(500, 8002, good, prediction).print("variant: prediction weights, 1 mm 2 ns seed");
  run_seeded(500, 8002, good, single81).print("variant: one pass at 81, 1 mm 2 ns seed");
  run_seeded(500, 8002, good, standard_daf(), true).print("variant: true side only, 1 mm 2 ns seed");
}

BOOST_AUTO_TEST_SUITE_END()
