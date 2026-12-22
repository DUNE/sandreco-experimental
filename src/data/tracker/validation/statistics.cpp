#include <validation/statistics.hpp>

#include <algorithm>
#include <cmath>

namespace sand::tracker::validation {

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

  ufw::json sample_summary(const std::vector<double>& values, tail_scale tail) {
    auto const c       = core(values, s_core_sigmas, s_core_iterations);
    ufw::json j        = ufw::json::object();
    j["n"]             = c.n;
    j["core_mean"]     = c.mean;
    j["core_sigma"]    = c.sigma;
    j["median"]        = quantile(values, 0.5);
    j["half_width_68"] = (quantile(values, 0.84) - quantile(values, 0.16)) / 2.;
    if (tail == tail_scale::values) {
      j["tail_3"] = tail_fraction(values, 3.);
    } else {
      std::vector<double> scaled;
      scaled.reserve(values.size());
      for (double x : values) {
        scaled.push_back(c.sigma > 0. ? (x - c.mean) / c.sigma : s_nan);
      }
      j["tail_3"] = tail_fraction(scaled, 3.);
    }
    return j;
  }

} // namespace sand::tracker::validation
