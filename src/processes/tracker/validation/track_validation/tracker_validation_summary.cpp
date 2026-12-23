#include <tracker_validation.hpp>
#include <tracker_validation_internal.hpp>

#include <kalman_engine/kalman_bridge/hypothesis.hpp>
#include <validation/output_files.hpp>
#include <validation/statistics.hpp>

#include <ufw/config.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

// The JSON summary of sand::tracker::tracker_validation, written at the end of the job (the class is documented in
// tracker_validation.cpp)

namespace sand::tracker {

  namespace {

    namespace val = sand::tracker::validation;
    using tt      = sand::tracker::track;
    using sand::tracker::tracker_validation_internal::s_pull_names;

  } // namespace

  void tracker_validation::write_summary() {
    auto const name_of = [this](int pdg) {
      auto const it = m_names.find(pdg);
      return it != m_names.end() ? it->second : std::to_string(pdg);
    };
    ufw::json s   = ufw::json::object();
    s["label"]    = m_label;
    s["events"]   = m_events;
    s["settings"] = {{"min_purity", m_min_purity},
                     {"min_hits", m_cut.min_hits},
                     {"min_stations_with_digits", m_cut.min_stations_with_digits},
                     {"photon_threshold", m_photon_threshold},
                     {"genie", m_genie}};

    // Tracks: matched, clones, fakes, purity
    auto track_rates = [](const std::vector<const track_row*>& rows) {
      std::size_t matched = 0, clone = 0, fake = 0;
      std::vector<double> purity;
      for (auto const* r : rows) {
        matched += r->track_class == static_cast<int>(val::track_class::matched);
        clone += r->track_class == static_cast<int>(val::track_class::clone);
        fake += r->track_class == static_cast<int>(val::track_class::fake);
        purity.push_back(r->purity);
      }
      double const n  = static_cast<double>(rows.size());
      ufw::json j     = {{"tracks", rows.size()}, {"matched", matched}, {"clones", clone}, {"fakes", fake}};
      j["clone_rate"] = rows.empty() ? val::s_nan : clone / n;
      j["fake_rate"]  = rows.empty() ? val::s_nan : fake / n;
      double sum      = 0.;
      std::size_t np  = 0;
      for (double x : purity) {
        if (std::isfinite(x)) {
          sum += x;
          ++np;
        }
      }
      j["purity_mean"] = np > 0 ? sum / static_cast<double>(np) : val::s_nan;
      return j;
    };
    std::map<std::string, std::vector<const track_row*>> by_species;
    std::vector<const track_row*> all_rows;
    for (auto const& r : m_track_rows) {
      all_rows.push_back(&r);
      by_species[r.pdg != 0 ? name_of(r.pdg) : std::string("none")].push_back(&r);
    }
    s["tracks"]            = track_rates(all_rows);
    s["tracks_by_species"] = ufw::json::object();
    for (auto const& [name, rows] : by_species) {
      s["tracks_by_species"][name] = track_rates(rows);
    }

    // Efficiency
    auto efficiency = [](const std::vector<const particle_row*>& rows) {
      std::size_t found = 0;
      for (auto const* q : rows) {
        found += q->found;
      }
      return ufw::json{{"reconstructable", rows.size()},
                       {"found", found},
                       {"efficiency", rows.empty() ? val::s_nan : static_cast<double>(found) / rows.size()}};
    };
    std::vector<const particle_row*> all_particles;
    std::map<std::string, std::vector<const particle_row*>> particles_by;
    for (auto const& q : m_particle_rows) {
      all_particles.push_back(&q);
      particles_by[name_of(q.pdg)].push_back(&q);
      particles_by[name_of(q.pdg) + (q.primary ? "/primary" : "/secondary")].push_back(&q);
      particles_by[q.primary ? "primary" : "secondary"].push_back(&q);
    }
    s["efficiency"] = {{"all", efficiency(all_particles)}};
    for (auto const& [name, rows] : particles_by) {
      s["efficiency"][name] = efficiency(rows);
    }

    // Fit quality of the primary matches, by group
    auto fit_quality = [](const std::vector<const track_row*>& rows) {
      std::size_t fits = 0, ok = 0, not_fitted = 0;
      std::vector<double> dp, chi2, sides;
      std::array<std::vector<double>, tt::state_size> pulls, residuals;
      for (auto const* r : rows) {
        if (r->status == static_cast<int>(tt::fit_status::not_fitted)) {
          ++not_fitted;
          continue;
        }
        ++fits;
        if (r->status != static_cast<int>(tt::fit_status::ok)) {
          continue;
        }
        ++ok;
        dp.push_back(r->dp_over_p);
        for (std::size_t k = 0; k < tt::state_size; ++k) {
          pulls[k].push_back(r->pulls[k]);
          residuals[k].push_back(r->residuals[k]);
        }
        if (r->ndf > 0.) {
          chi2.push_back(r->chi2 / r->ndf);
        }
        if (r->sides_checked > 0) {
          sides.push_back(r->sides_correct);
        }
      }
      ufw::json j       = {{"tracks", rows.size()}, {"not_fitted", not_fitted}, {"fits", fits}, {"ok", ok}};
      j["success_rate"] = fits > 0 ? static_cast<double>(ok) / fits : val::s_nan;
      j["dp_over_p"]    = val::sample_summary(dp, val::tail_scale::core_sigmas);
      j["pulls"]        = ufw::json::object();
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["pulls"][s_pull_names[k]] = val::sample_summary(pulls[k], val::tail_scale::values);
      }
      j["residuals"] = ufw::json::object();
      for (std::size_t k = 0; k < tt::state_size; ++k) {
        j["residuals"][s_pull_names[k]] = val::sample_summary(residuals[k], val::tail_scale::core_sigmas);
      }
      j["chi2_ndf_median"] = val::quantile(chi2, 0.5);
      double sum           = 0.;
      for (double x : sides) {
        sum += x;
      }
      j["sides_correct"] = sides.empty() ? val::s_nan : sum / static_cast<double>(sides.size());
      return j;
    };
    std::map<std::string, std::vector<const track_row*>> fit_groups;
    for (auto const& r : m_track_rows) {
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      std::string const dir    = r.direction == static_cast<int>(tt::fit_direction::along_motion) ? "along" : "against";
      std::string const origin = r.primary ? "primary" : "secondary";
      std::string const sp     = name_of(r.pdg);
      for (auto const& g : {std::string("all"), dir, origin + "/" + dir, sp, sp + "/" + origin + "/" + dir}) {
        fit_groups[g].push_back(&r);
      }
    }
    s["fit"] = ufw::json::object();
    for (auto const& [name, rows] : fit_groups) {
      s["fit"][name] = fit_quality(rows);
    }

    // Hypothesis summaries of the primary matches, by true species and hypothesis
    s["hypotheses"] = ufw::json::object();
    std::map<std::string, std::map<int, std::array<std::vector<double>, 3>>> hyp_values; // chi2/ndf, dp/p, pull
    std::map<std::string, std::map<int, std::array<std::size_t, 2>>> hyp_counts;         // fits, ok
    for (auto const& r : m_track_rows) {
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      for (std::size_t k = 0; k < r.hyp_code.size(); ++k) {
        auto& c = hyp_counts[name_of(r.pdg)][r.hyp_code[k]];
        ++c[0];
        if (r.hyp_status[k] != static_cast<int>(tt::fit_status::ok)) {
          continue;
        }
        ++c[1];
        auto& v = hyp_values[name_of(r.pdg)][r.hyp_code[k]];
        v[0].push_back(r.hyp_chi2_ndf[k]);
        v[1].push_back(r.hyp_dp_over_p[k]);
        v[2].push_back(r.hyp_pull_qop[k]);
      }
    }
    for (auto const& [sp, by_code] : hyp_counts) {
      for (auto const& [code, c] : by_code) {
        auto const& v                             = hyp_values[sp][code];
        ufw::json j                               = {{"fits", c[0]}, {"ok", c[1]}};
        j["chi2_ndf_median"]                      = val::quantile(v[0], 0.5);
        j["dp_over_p"]                            = val::sample_summary(v[1], val::tail_scale::core_sigmas);
        j["pull_qop"]                             = val::sample_summary(v[2], val::tail_scale::values);
        s["hypotheses"][sp][std::to_string(code)] = j;
      }
    }

    // Electrons and positrons
    std::vector<const particle_row*> e_particles;
    for (auto const& q : m_particle_rows) {
      if (sand::tracker::kalman::is_electron(q.pdg)) {
        e_particles.push_back(&q);
      }
    }
    ufw::json e          = efficiency(e_particles);
    std::size_t e_tracks = 0, e_not_fitted = 0;
    std::map<std::string, std::size_t> status_reasons;
    auto const& rf = m_axes.at("radiated_fraction");
    std::vector<std::vector<const track_row*>> by_photon(static_cast<std::size_t>(rf.bins));
    std::vector<std::vector<const track_row*>> by_loss(static_cast<std::size_t>(rf.bins));
    auto const bin_of = [&rf](double f) {
      if (!(f >= rf.min) || !(f < rf.max)) {
        return -1;
      }
      return static_cast<int>((f - rf.min) / (rf.max - rf.min) * rf.bins);
    };
    for (auto const& r : m_track_rows) {
      if (!sand::tracker::kalman::is_electron(r.pdg) || r.track_class == static_cast<int>(val::track_class::fake)) {
        continue;
      }
      ++e_tracks;
      if (r.status == static_cast<int>(tt::fit_status::not_fitted)) {
        ++e_not_fitted;
        ++status_reasons[r.status_reason];
      }
      if (r.track_class != static_cast<int>(val::track_class::matched)) {
        continue;
      }
      if (int const b = bin_of(r.photon_fraction); b >= 0 && b < rf.bins) {
        by_photon[static_cast<std::size_t>(b)].push_back(&r);
      }
      if (int const b = bin_of(r.loss_fraction); b >= 0 && b < rf.bins) {
        by_loss[static_cast<std::size_t>(b)].push_back(&r);
      }
    }
    e["tracks"]              = e_tracks;
    e["not_fitted"]          = e_not_fitted;
    e["not_fitted_fraction"] = e_tracks > 0 ? static_cast<double>(e_not_fitted) / e_tracks : val::s_nan;
    e["status_reasons"]      = ufw::json::object();
    for (auto const& [reason, n] : status_reasons) {
      e["status_reasons"][reason] = n;
    }
    auto binned = [&](const std::vector<std::vector<const track_row*>>& groups) {
      ufw::json out = ufw::json::array();
      for (int b = 0; b < rf.bins; ++b) {
        double const lo = rf.min + (rf.max - rf.min) * b / rf.bins;
        double const hi = rf.min + (rf.max - rf.min) * (b + 1) / rf.bins;
        auto j          = fit_quality(groups[static_cast<std::size_t>(b)]);
        out.push_back({{"range", {lo, hi}},
                       {"tracks", j["tracks"]},
                       {"fits", j["fits"]},
                       {"ok", j["ok"]},
                       {"dp_over_p", j["dp_over_p"]}});
      }
      return out;
    };
    e["versus_photon_fraction"] = binned(by_photon);
    e["versus_loss_fraction"]   = binned(by_loss);
    s["electrons"]              = e;

    val::nan_to_null(s);
    m_summary << s.dump(1) << '\n';
    m_summary.close();
  }

} // namespace sand::tracker
