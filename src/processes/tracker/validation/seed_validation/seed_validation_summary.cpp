#include "seed_validation.hpp"
#include "seed_validation_internal.hpp"

#include <validation/output_files.hpp>
#include <validation/statistics.hpp>

#include <ufw/config.hpp>

#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

// The JSON summary of sand::tracker::seed_validation, written at the end of the job (the class is documented in
// seed_validation.cpp)

namespace sand::tracker {

  namespace {

    namespace val = sand::tracker::validation;
    using tt      = sand::tracker::track;
    using sand::tracker::seed_validation_internal::s_par_names;

    /// Edges of the bins of the summary versus momentum [MeV] and polar angle [rad]; the last bin is open
    const std::vector<double> s_p_edges{0., 100., 200., 300., 500., 750., 1000., 1500., 2000., 3000., 5000.};
    const std::vector<double> s_theta_edges{0., 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0, 3.2};

    /// Fraction of the values with |x| <= limit, NaN counted as outside; NaN for an empty sample
    double fraction_within(const std::vector<double>& v, double limit) {
      if (v.empty()) {
        return val::s_nan;
      }
      std::size_t n = 0;
      for (double x : v) {
        n += std::abs(x) <= limit;
      }
      return static_cast<double>(n) / static_cast<double>(v.size());
    }

    /// Position of x in the bins of edges, the last one open; -1 below the first edge or for NaN
    int bin_of(const std::vector<double>& edges, double x) {
      if (!(x >= edges.front())) {
        return -1;
      }
      for (std::size_t k = 1; k < edges.size(); ++k) {
        if (x < edges[k]) {
          return static_cast<int>(k) - 1;
        }
      }
      return static_cast<int>(edges.size()) - 1;
    }

  } // namespace

  void seed_validation::write_summary() {
    auto const name_of = [this](int pdg) {
      auto const it = m_names.find(pdg);
      return it != m_names.end() ? it->second : std::to_string(pdg);
    };
    ufw::json s   = ufw::json::object();
    s["label"]    = m_label;
    s["events"]   = m_events;
    s["windows"]  = m_windows;
    s["settings"] = {{"min_purity", m_min_purity},
                     {"min_hits", m_cut.min_hits},
                     {"min_stations_with_digits", m_cut.min_stations_with_digits}};

    // Seeds: matched, clones, fakes
    std::size_t matched = 0, clones = 0, fakes = 0;
    for (auto const& r : m_seed_rows) {
      matched += r.seed_class == static_cast<int>(val::track_class::matched);
      clones += r.seed_class == static_cast<int>(val::track_class::clone);
      fakes += r.seed_class == static_cast<int>(val::track_class::fake);
    }
    double const n_seeds = static_cast<double>(m_seed_rows.size());
    s["seeds"]           = {{"seeds", m_seed_rows.size()},
                            {"primary_matches", matched},
                            {"clones", clones},
                            {"fakes", fakes},
                            {"quality_failures", m_quality_failures},
                            {"fake_rate", m_seed_rows.empty() ? val::s_nan : fakes / n_seeds},
                            {"per_event", m_events > 0 ? n_seeds / static_cast<double>(m_events) : val::s_nan}};

    // Efficiency and seeds per particle
    auto const efficiency = [](const std::vector<const particle_row*>& rows) {
      std::size_t found = 0;
      std::vector<double> per;
      for (auto const* q : rows) {
        found += q->found;
        per.push_back(q->seeds);
      }
      ufw::json j     = {{"particles", rows.size()}, {"found", found}};
      j["efficiency"] = rows.empty() ? val::s_nan : static_cast<double>(found) / static_cast<double>(rows.size());
      double sum      = 0.;
      for (double x : per) {
        sum += x;
      }
      j["seeds_per_particle_mean"]   = rows.empty() ? val::s_nan : sum / static_cast<double>(rows.size());
      j["seeds_per_particle_median"] = val::quantile(per, 0.5);
      return j;
    };
    std::map<std::string, std::vector<const particle_row*>> groups;
    std::vector<std::vector<const particle_row*>> by_p(s_p_edges.size()), by_theta(s_theta_edges.size());
    for (auto const& q : m_particle_rows) {
      groups["all"].push_back(&q);
      groups[q.primary ? "primary" : "secondary"].push_back(&q);
      groups[name_of(q.pdg)].push_back(&q);
      groups[name_of(q.pdg) + (q.primary ? "/primary" : "/secondary")].push_back(&q);
      int const bp = bin_of(s_p_edges, q.p_production);
      int const bt = bin_of(s_theta_edges, q.theta_production);
      if (bp >= 0) {
        by_p[static_cast<std::size_t>(bp)].push_back(&q);
      }
      if (bt >= 0) {
        by_theta[static_cast<std::size_t>(bt)].push_back(&q);
      }
    }
    ufw::json eff = ufw::json::object();
    for (auto const& [name, rows] : groups) {
      eff[name] = efficiency(rows);
    }
    auto const binned = [&](const std::vector<double>& edges,
                            const std::vector<std::vector<const particle_row*>>& bins) {
      ufw::json a = ufw::json::array();
      for (std::size_t k = 0; k < edges.size(); ++k) {
        ufw::json j = efficiency(bins[k]);
        j["min"]    = edges[k];
        j["max"]    = k + 1 < edges.size() ? edges[k + 1] : val::s_nan;
        a.push_back(j);
      }
      return a;
    };
    s["efficiency"]                 = eff;
    s["efficiency_versus_momentum"] = binned(s_p_edges, by_p);
    s["efficiency_versus_theta"]    = binned(s_theta_edges, by_theta);

    // Matched seeds: residuals, pulls, dp/p, charge, versus the true momentum on the seed plane
    auto const quality = [](const std::vector<const seed_row*>& rows) {
      ufw::json j = ufw::json::object();
      std::array<std::vector<double>, tt::state_size> res, pull;
      std::vector<double> dp;
      std::size_t charge = 0, with_truth = 0;
      for (auto const* r : rows) {
        if (!std::isfinite(r->truth[tt::T])) {
          continue;
        }
        ++with_truth;
        charge += r->charge_correct;
        dp.push_back(r->dp_over_p);
        for (std::size_t k = 0; k < tt::state_size; ++k) {
          res[k].push_back(r->residuals[k]);
          pull[k].push_back(r->pulls[k]);
        }
      }
      j["seeds"]          = rows.size();
      j["with_truth"]     = with_truth;
      j["charge_correct"] = with_truth > 0 ? static_cast<double>(charge) / static_cast<double>(with_truth) : val::s_nan;
      j["dp_over_p"]      = val::sample_summary(dp, val::tail_scale::core_sigmas);
      // Reporting thresholds: each is part of the definition of its key, whose name carries the value
      j["dp_over_p_within_20"] = fraction_within(dp, 0.2);
      j["t_within_2"]          = fraction_within(res[tt::T], 2.);
      j["t_within_5"]          = fraction_within(res[tt::T], 5.);
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["residual_" + std::string(s_par_names[k])] = val::sample_summary(res[k], val::tail_scale::core_sigmas);
        j["pull_" + std::string(s_par_names[k])]     = val::sample_summary(pull[k], val::tail_scale::values);
      }
      return j;
    };
    std::map<std::string, std::vector<const seed_row*>> mgroups;
    std::vector<std::vector<const seed_row*>> mby_p(s_p_edges.size());
    for (auto const& r : m_seed_rows) {
      if (r.seed_class == static_cast<int>(val::track_class::fake)) {
        continue;
      }
      mgroups["all"].push_back(&r);
      mgroups[r.views_min >= 3 ? "three_views" : "two_views"].push_back(&r);
      mgroups[name_of(r.pdg)].push_back(&r);
      int const bp = bin_of(s_p_edges, r.p_true);
      if (bp >= 0) {
        mby_p[static_cast<std::size_t>(bp)].push_back(&r);
      }
    }
    ufw::json mq = ufw::json::object();
    for (auto const& [name, rows] : mgroups) {
      mq[name] = quality(rows);
    }
    s["matched"] = mq;
    ufw::json qp = ufw::json::array();
    for (std::size_t k = 0; k < s_p_edges.size(); ++k) {
      ufw::json j = quality(mby_p[k]);
      j["min"]    = s_p_edges[k];
      j["max"]    = k + 1 < s_p_edges.size() ? s_p_edges[k + 1] : val::s_nan;
      qp.push_back(j);
    }
    s["matched_versus_momentum"] = qp;

    // Pairs of seeds in one window
    auto const pairs = [](const std::vector<const pair_row*>& rows) {
      std::vector<double> dt, sig, signif, dtt;
      for (auto const* p : rows) {
        dt.push_back(std::abs(p->dt));
        sig.push_back(p->sigma);
        signif.push_back(p->sigma > 0. ? std::abs(p->dt) / p->sigma : val::s_nan);
        dtt.push_back(std::abs(p->dt_true));
      }
      ufw::json j              = {{"pairs", rows.size()}};
      j["abs_dt_median"]       = val::quantile(dt, 0.5);
      j["abs_dt_true_median"]  = val::quantile(dtt, 0.5);
      j["sigma_median"]        = val::quantile(sig, 0.5);
      j["significance_median"] = val::quantile(signif, 0.5);
      // Reporting thresholds of 3 and 5 sigma: part of the definition of the keys
      j["significance_above_3"] = signif.empty() ? val::s_nan : 1. - fraction_within(signif, 3.);
      j["significance_above_5"] = signif.empty() ? val::s_nan : 1. - fraction_within(signif, 5.);
      return j;
    };
    std::vector<const pair_row*> same, different;
    for (auto const& p : m_pair_rows) {
      (p.same_interaction ? same : different).push_back(&p);
    }
    s["windows_with_two_interactions"] = m_windows_two_interactions;
    s["pairs_same_interaction"]        = pairs(same);
    s["pairs_different_interactions"]  = pairs(different);

    val::nan_to_null(s);
    m_summary << s.dump(1) << '\n';
    m_summary.close();
  }

} // namespace sand::tracker
