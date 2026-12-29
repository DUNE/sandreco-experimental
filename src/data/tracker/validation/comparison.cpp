#include <validation/comparison.hpp>

#include <cmath>

namespace sand::tracker::validation {

  state_comparison compare_state(const sand::tracker::track::site& s,
                                 const sand::tracker::mc_truth::plane_crossing& truth, double charge) {
    using tt = sand::tracker::track;
    state_comparison c;
    double const qop   = s.state[tt::QOP];
    double const p_fit = std::abs(charge) / std::abs(qop);
    c.dp_over_p        = (p_fit - truth.p) / truth.p;
    c.charge_correct   = qop != 0. && (qop > 0.) == (truth.qop > 0.);
    std::array<double, tt::state_size> const true_par{truth.x, truth.y, truth.tx, truth.ty, truth.qop, truth.t};
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      double const var = s.cov(k, k);
      c.residuals[k]   = s.state[k] - true_par[k];
      c.pulls[k]       = var > 0. ? c.residuals[k] / std::sqrt(var) : s_nan;
    }
    return c;
  }

  state_comparison compare_seed(const sand::tracker::seed& s, const sand::tracker::mc_truth::plane_crossing& truth,
                                double charge) {
    using tt = sand::tracker::track;
    state_comparison c;
    double const qop = s.state.qop();
    double const p   = qop != 0. ? std::abs(charge) / std::abs(qop) : HUGE_VAL;
    c.dp_over_p      = (p - truth.p) / truth.p;
    c.charge_correct = qop != 0. && (qop > 0.) == (truth.qop > 0.);
    std::array<double, tt::state_size> const true_par{truth.x, truth.y, truth.tx, truth.ty, truth.qop, truth.t};
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      double const var = s.state.cov(k, k);
      c.residuals[k]   = s.state.par[k] - true_par[k];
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

  bool side_correct(const sand::tracker::track::hit_on_track& a, const sand::tracker::track::hit_on_track& b,
                    int true_side) {
    if (!(a.weight != b.weight)) {
      return false;
    }
    auto const& best = a.weight > b.weight ? a : b;
    return static_cast<int>(best.side) == true_side;
  }

} // namespace sand::tracker::validation
