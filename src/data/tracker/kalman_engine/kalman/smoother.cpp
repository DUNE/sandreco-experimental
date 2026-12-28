#include "smoother.hpp"

#include <tracker_kalman/update.hpp>

namespace sand::tracker::kalman {

  std::optional<std::vector<state>> smooth(const std::vector<filter_step>& steps) {
    std::vector<state> out(steps.size());
    if (steps.empty()) {
      return out;
    }
    out.back() = steps.back().filtered;
    for (int k = static_cast<int>(steps.size()) - 2; k >= 0; --k) {
      auto const& cur          = steps[k];
      auto const& next         = steps[k + 1];
      state::sym_matrix_t Cinv = next.predicted.cov;
      if (!Cinv.Invert()) {
        return std::nullopt;
      }
      state::matrix_t const Gk = cur.filtered.cov * ROOT::Math::Transpose(next.F) * Cinv; // smoother gain G_k
      out[k]                   = cur.filtered;
      out[k].par += Gk * (out[k + 1].par - next.predicted.par);
      state::matrix_t const dC = out[k + 1].cov - next.predicted.cov;
      state::matrix_t const C  = cur.filtered.cov + Gk * dC * ROOT::Math::Transpose(Gk);
      out[k].cov               = detail::symmetrize(C);
    }
    return out;
  }

} // namespace sand::tracker::kalman
