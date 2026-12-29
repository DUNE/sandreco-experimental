#include "update.hpp"

namespace sand::tracker::kalman {

  state::sym_matrix_t detail::symmetrize(const state::matrix_t& C) {
    // Element by element: SMatrix has no assignment from a general to a symmetric matrix (see update.hpp)
    state::sym_matrix_t out;
    for (unsigned int i = 0; i < state::s_dim; ++i) {
      for (unsigned int j = 0; j <= i; ++j) {
        out(i, j) = 0.5 * (C(i, j) + C(j, i));
      }
    }
    return out;
  }

  state update(const state& in, const expected_measurement& expected, const measurement& measured) {
    state::vector_t const& H  = expected.derivatives;
    state::vector_t const CHt = in.cov * H;
    double const S            = ROOT::Math::Dot(H, CHt) + measured.variance; // variance of the residual
    state::vector_t const K   = CHt / S;

    state out = in;
    out.par += K * (measured.value - expected.value);

    // Joseph form: (I - K H) C (I - K H)^T + K V K^T; see docs/kalman/measurement_update.md, section "Gain K
    // and update", for its derivation, and section "Equivalent forms of the covariance update" for its equivalence
    // with the short and the information forms
    state::matrix_t const IKH = state::matrix_t(ROOT::Math::SMatrixIdentity{}) - ROOT::Math::TensorProd(K, H);
    state::matrix_t C         = IKH * in.cov * ROOT::Math::Transpose(IKH);
    C += measured.variance * ROOT::Math::TensorProd(K, K);
    out.cov = detail::symmetrize(C);
    return out;
  }

} // namespace sand::tracker::kalman
