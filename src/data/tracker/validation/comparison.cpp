#include <validation/comparison.hpp>

#include <cmath>

namespace sand::tracker::validation {

  state_comparison compare_state(const state& reco, const mc_truth::plane_crossing& truth, double charge) {
    state_comparison c;
    double const p_reco = std::abs(charge) / std::abs(reco.qop());
    c.dp_over_p         = (p_reco - truth.p) / truth.p;
    c.charge_correct    = reco.qop() != 0. && (reco.qop() > 0.) == (truth.qop > 0.);
    std::array<double, state::s_dim> const true_par{truth.x, truth.y, truth.tx, truth.ty, truth.qop, truth.t};
    for (unsigned int k = 0; k < state::s_dim; ++k) {
      double const variance = reco.cov(k, k);
      c.residuals[k]        = reco.par[k] - true_par[k];
      c.pulls[k]            = variance > 0. ? c.residuals[k] / std::sqrt(variance) : s_nan;
    }
    return c;
  }

} // namespace sand::tracker::validation
