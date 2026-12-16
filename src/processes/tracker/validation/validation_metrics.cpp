#include <validation_metrics.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace sand::tracker::validation {

  association associate(const std::vector<std::size_t>& digits,
                        const std::vector<sand::tracker::mc_truth::digit_truth>& truth, double min_purity) {
    association a;
    a.hits = digits.size();
    std::map<int, std::size_t> count; // ordered by track id: the lowest id wins a tie
    for (std::size_t i : digits) {
      if (i >= truth.size()) {
        UFW_EXCEPT(std::out_of_range,
                   fmt::format("sand::tracker::validation::associate: digit {} beyond the {} digits of the truth", i,
                               truth.size()));
      }
      int const owner = truth[i].owner;
      if (owner != mc_truth::no_particle) {
        ++count[owner];
      }
    }
    for (auto const& [id, n] : count) {
      if (n > a.owned) {
        a.particle = id;
        a.owned    = n;
      }
    }
    if (a.hits > 0) {
      a.purity = static_cast<double>(a.owned) / static_cast<double>(a.hits);
    }
    a.matched = a.particle != mc_truth::no_particle && a.purity >= min_purity;
    return a;
  }

  std::vector<std::size_t> distinct_hits(const sand::tracker::track& t) {
    std::vector<std::size_t> out;
    for (auto const& s : t.sites) {
      for (auto const& h : s.hits) {
        std::size_t const key = h.hit.get();
        if (std::find(out.begin(), out.end(), key) == out.end()) {
          out.push_back(key);
        }
      }
    }
    return out;
  }

  std::vector<track_class> classify(const std::vector<association>& assoc) {
    std::vector<track_class> out(assoc.size(), track_class::fake);
    std::map<int, std::size_t> best; // particle -> position of its primary match
    for (std::size_t i = 0; i < assoc.size(); ++i) {
      auto const& a = assoc[i];
      if (!a.matched) {
        continue;
      }
      auto const it = best.find(a.particle);
      if (it == best.end()) {
        best.emplace(a.particle, i);
        continue;
      }
      auto const& b = assoc[it->second];
      if (a.purity > b.purity || (a.purity == b.purity && a.owned > b.owned)) {
        it->second = i;
      }
    }
    for (std::size_t i = 0; i < assoc.size(); ++i) {
      if (assoc[i].matched) {
        out[i] = best.at(assoc[i].particle) == i ? track_class::matched : track_class::clone;
      }
    }
    return out;
  }

  std::optional<std::string> check(const reconstructable_cut& cut) {
    if (cut.min_hits < 1) {
      return fmt::format("'reconstructable.min_hits' must be an integer of at least 1, got {}.", cut.min_hits);
    }
    if (cut.min_stations_with_digits < 1) {
      return fmt::format("'reconstructable.min_stations_with_digits' must be an integer of at least 1, got {}.",
                         cut.min_stations_with_digits);
    }
    return std::nullopt;
  }

  bool reconstructable(double charge, std::size_t hits, std::size_t stations_with_digits,
                       const reconstructable_cut& cut) {
    if (auto const problem = check(cut)) {
      UFW_EXCEPT(std::invalid_argument, fmt::format("sand::tracker::validation::reconstructable: {}", *problem));
    }
    return charge != 0. && hits >= cut.min_hits && stations_with_digits >= cut.min_stations_with_digits;
  }

  state_comparison compare_state(const sand::tracker::track::site& s,
                                 const sand::tracker::mc_truth::plane_crossing& truth, double charge) {
    using tt = sand::tracker::track;
    state_comparison c;
    double const p_fit = std::abs(charge) / std::abs(s.state[tt::QOP]);
    c.dp_over_p        = (p_fit - truth.p) / truth.p;
    std::array<double, tt::state_size> const true_par{truth.x, truth.y, truth.tx, truth.ty, truth.qop, truth.t};
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      double const var = s.cov(k, k);
      c.residuals[k]   = s.state[k] - true_par[k];
      c.pulls[k]       = var > 0. ? c.residuals[k] / std::sqrt(var) : s_nan;
    }
    return c;
  }

  seed_comparison compare_seed(const sand::tracker::seed& s, const sand::tracker::mc_truth::plane_crossing& truth,
                               double charge) {
    using tt = sand::tracker::track;
    seed_comparison c;
    double const qop = s.state[tt::QOP];
    double const p   = qop != 0. ? std::abs(charge) / std::abs(qop) : HUGE_VAL;
    c.dp_over_p      = (p - truth.p) / truth.p;
    c.charge_correct = qop != 0. && (qop > 0.) == (truth.qop > 0.);
    std::array<double, tt::state_size> const true_par{truth.x, truth.y, truth.tx, truth.ty, truth.qop, truth.t};
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      double const var = s.cov(k, k);
      c.residuals[k]   = s.state[k] - true_par[k];
      c.pulls[k]       = var > 0. ? c.residuals[k] / std::sqrt(var) : s_nan;
    }
    return c;
  }

  state_comparison compare_hypothesis(const sand::tracker::track::hypothesis_fit& h,
                                      const sand::tracker::mc_truth::plane_crossing& truth, double charge) {
    using tt = sand::tracker::track;
    state_comparison c;
    c.dp_over_p      = (std::abs(charge) / std::abs(h.qop) - truth.p) / truth.p;
    c.pulls[tt::QOP] = h.qop_sigma > 0. ? (h.qop - truth.qop) / h.qop_sigma : s_nan;
    return c;
  }

  int true_side(double x, double y, double head_x, double head_y, double ux, double uy) {
    double const nx = -uy, ny = ux; // n = z x u
    return nx * (x - head_x) + ny * (y - head_y) >= 0. ? +1 : -1;
  }

  bool side_correct(const sand::tracker::track::hit_on_track& a, const sand::tracker::track::hit_on_track& b,
                    int true_side) {
    if (!(a.weight != b.weight)) {
      return false;
    }
    auto const& best = a.weight > b.weight ? a : b;
    return static_cast<int>(best.side) == true_side;
  }

  core_statistics core(const std::vector<double>& values, double k, int iterations) {
    std::vector<double> v;
    v.reserve(values.size());
    for (double x : values) {
      if (std::isfinite(x)) {
        v.push_back(x);
      }
    }
    core_statistics out;
    out.n = v.size();
    if (v.size() < 2) {
      return out;
    }
    double sum = 0.;
    for (double x : v) {
      sum += x;
    }
    double m  = sum / static_cast<double>(v.size());
    double ss = 0.;
    for (double x : v) {
      ss += (x - m) * (x - m);
    }
    double r = std::sqrt(ss / static_cast<double>(v.size()));
    for (int it = 0; it < iterations; ++it) {
      double s1 = 0., s2 = 0.;
      std::size_t n = 0;
      for (double x : v) {
        if (std::abs(x - m) < k * r) {
          s1 += x;
          s2 += x * x;
          ++n;
        }
      }
      if (n < 2) {
        break;
      }
      m = s1 / static_cast<double>(n);
      r = std::sqrt(std::max(0., s2 / static_cast<double>(n) - m * m));
    }
    out.mean  = m;
    out.sigma = r;
    return out;
  }

  double quantile(std::vector<double> values, double p) {
    values.erase(std::remove_if(values.begin(), values.end(), [](double x) { return !std::isfinite(x); }),
                 values.end());
    if (values.empty()) {
      return s_nan;
    }
    std::sort(values.begin(), values.end());
    double const pos    = p * static_cast<double>(values.size() - 1);
    auto const i        = static_cast<std::size_t>(std::floor(pos));
    std::size_t const j = std::min(i + 1, values.size() - 1);
    return values[i] + (pos - static_cast<double>(i)) * (values[j] - values[i]);
  }

  double tail_fraction(const std::vector<double>& values, double limit) {
    std::size_t n = 0, out = 0;
    for (double x : values) {
      if (std::isfinite(x)) {
        ++n;
        if (std::abs(x) > limit) {
          ++out;
        }
      }
    }
    return n > 0 ? static_cast<double>(out) / static_cast<double>(n) : s_nan;
  }

  double energy_loss_fraction(double p_a, double p_b, double mass) {
    double const e_a = std::hypot(p_a, mass);
    double const e_b = std::hypot(p_b, mass);
    return (e_a - e_b) / e_a;
  }

  double radiated_fraction(const std::vector<emitted_photon>& photons, double t_a, double t_b, double threshold,
                           double energy_a) {
    if (!(energy_a > 0.) || std::isnan(t_a) || std::isnan(t_b)) {
      return s_nan;
    }
    double sum = 0.;
    for (auto const& g : photons) {
      if (g.time >= t_a && g.time <= t_b && g.energy >= threshold) {
        sum += g.energy;
      }
    }
    return sum / energy_a;
  }

} // namespace sand::tracker::validation
