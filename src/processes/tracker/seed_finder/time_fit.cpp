#include "time_fit.hpp"

#include <Math/CholeskyDecomp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace sand::tracker {

  namespace {

    using hit_list = std::vector<const kalman::located_hit*>;

    /// The sides of all the wires: bit i is the side of wire i, 0 for -1 and 1 for +1
    using side_bits = unsigned int;

    /// A wire in the linear problem around a state, for the two sides
    struct linear_wire {
      std::array<double, 2> residual;             ///< TDC - expected [ns]
      std::array<state::vector_t, 2> derivatives; ///< Of the expected TDC, with respect to the state
      double variance;                            ///< Of the TDC [ns^2]
    };

    struct solution {
      state::vector_t correction; ///< To the state
      double chi2;
    };

    /// The normal equations of a least squares: matrix * correction = gradient
    struct normal_equations {
      state::sym_matrix_t matrix;
      state::vector_t gradient;
    };

    std::optional<std::vector<linear_wire>> linearise(const state& from, const hit_list& hits, const particle& particle,
                                                      const tracker_kalman& kalman) {
      std::vector<linear_wire> wires;
      auto const& material = kalman.propagation().material;
      for (auto const* hit : hits) {
        double const z       = hit->wire->z();
        double const lengths = material.radiation_lengths(from.position(), from.direction(), z);
        auto const at_wire   = kalman.propagate_to_plane(from, z, particle, lengths);
        if (!at_wire) {
          return std::nullopt;
        }
        linear_wire wire{};
        wire.variance = hit->calibration.time_resolution * hit->calibration.time_resolution;
        for (int bit : {0, 1}) {
          auto const expected   = kalman.expected_tdc(at_wire->state, *hit->wire, bit == 0 ? -1 : +1);
          wire.residual[bit]    = hit->tdc - expected.value;
          wire.derivatives[bit] = expected.derivatives * at_wire->jacobian;
        }
        wires.push_back(wire);
      }
      return wires;
    }

    /// The chi2 of the wires after a correction. The distance from a wire is never negative, so the side is the one
    /// with the later signal.
    double chi2_of(const std::vector<linear_wire>& wires, const state::vector_t& correction) {
      double chi2 = 0.;
      for (auto const& wire : wires) {
        double const residual = std::min(wire.residual[0] - ROOT::Math::Dot(wire.derivatives[0], correction),
                                         wire.residual[1] - ROOT::Math::Dot(wire.derivatives[1], correction));
        chi2 += residual * residual / wire.variance;
      }
      return chi2;
    }

    /// The term (q/p)^2 / prior_qop^2 of the sum to minimise, where q/p is that of the corrected state
    normal_equations prior_equations(double qop, double prior_qop) {
      double const weight = 1. / (prior_qop * prior_qop);
      normal_equations equations;
      equations.matrix(state::QOP, state::QOP) = weight;
      equations.gradient[state::QOP]           = -weight * qop;
      return equations;
    }

    /// The term residual^2 / variance of a wire
    void add_wire(normal_equations& equations, const linear_wire& wire, unsigned int side) {
      auto const& a = wire.derivatives[side];
      for (unsigned int row = 0; row < state::s_dim; ++row) {
        double const weighted = a[row] / wire.variance;
        equations.gradient[row] += weighted * wire.residual[side];
        for (unsigned int column = 0; column <= row; ++column) {
          equations.matrix(row, column) += weighted * a[column];
        }
      }
    }

    using solutions_by_sides = std::vector<std::optional<solution>>;

    /// The solutions of all the combinations of sides of the wires from the given one on. The equations have the wires
    /// before it, with the given sides: the combinations with the same first wires share their sums.
    void solve_from(std::size_t first, side_bits sides, const normal_equations& equations,
                    const std::vector<linear_wire>& wires, solutions_by_sides& solutions) {
      if (first == wires.size()) {
        ROOT::Math::CholeskyDecomp<double, state::s_dim> const decomposition(equations.matrix);
        auto correction = equations.gradient;
        if (decomposition.Solve(correction)) {
          solutions[sides] = solution{correction, chi2_of(wires, correction)};
        }
        return;
      }
      for (side_bits side : {0u, 1u}) {
        auto with_wire = equations;
        add_wire(with_wire, wires[first], side);
        solve_from(first + 1, sides | (side << first), with_wire, wires, solutions);
      }
    }

    /// The sides of the smallest chi2, or nothing without solutions
    std::optional<side_bits> best_sides(const solutions_by_sides& solutions) {
      std::optional<side_bits> best;
      for (side_bits sides = 0; sides < solutions.size(); ++sides) {
        if (solutions[sides] && (!best || solutions[sides]->chi2 < solutions[*best]->chi2)) {
          best = sides;
        }
      }
      return best;
    }

    /// The difference between the best solution and the one, among those within ambiguity_chi2, with the most different
    /// time; zero if there is no other
    state::vector_t ambiguity(const solutions_by_sides& solutions, const solution& best, double ambiguity_chi2) {
      state::vector_t largest;
      for (auto const& other : solutions) {
        if (other && other->chi2 - best.chi2 <= ambiguity_chi2) {
          state::vector_t const difference = other->correction - best.correction;
          if (std::abs(difference[state::T]) > std::abs(largest[state::T])) {
            largest = difference;
          }
        }
      }
      return largest;
    }

    void add_outer_product(state::sym_matrix_t& covariance, const state::vector_t& v) {
      for (unsigned int row = 0; row < state::s_dim; ++row) {
        for (unsigned int column = 0; column <= row; ++column) {
          covariance(row, column) += v[row] * v[column];
        }
      }
    }

    /// The solution of the first pass
    struct first_pass {
      state corrected;
      side_bits sides;
      state::vector_t ambiguity; ///< Difference from the ambiguous solution most different in time
    };

    std::optional<first_pass> choose_sides(const state& start, const hit_list& hits, const particle& particle,
                                           const tracker_kalman& kalman, const time_fit_settings& settings) {
      state from = start;
      // The problem is linear in the time, so any value is good: one near the signals avoids large numbers
      from.par[state::T] = hits.front()->tdc;
      auto const wires   = linearise(from, hits, particle, kalman);
      if (!wires) {
        return std::nullopt;
      }
      solutions_by_sides solutions(std::size_t{1} << wires->size());
      solve_from(0, 0, prior_equations(from.qop(), settings.prior_qop), *wires, solutions);
      auto const sides = best_sides(solutions);
      if (!sides) {
        return std::nullopt;
      }
      auto const& best = *solutions[*sides];
      from.par += best.correction;
      return first_pass{from, *sides, ambiguity(solutions, best, settings.ambiguity_chi2)};
    }

    /// Solve again around the solution of the first pass, with the same sides
    std::optional<state> improve(const first_pass& first, const hit_list& hits, const particle& particle,
                                 const tracker_kalman& kalman, double prior_qop) {
      state improved   = first.corrected;
      auto const wires = linearise(improved, hits, particle, kalman);
      if (!wires) {
        return std::nullopt;
      }
      auto equations = prior_equations(improved.qop(), prior_qop);
      for (std::size_t i = 0; i < wires->size(); ++i) {
        add_wire(equations, (*wires)[i], (first.sides >> i) & 1u);
      }
      if (!equations.matrix.InvertChol()) {
        return std::nullopt;
      }
      improved.par += equations.matrix * equations.gradient;
      improved.cov = equations.matrix;
      add_outer_product(improved.cov, first.ambiguity);
      return improved;
    }

  } // namespace

  std::optional<time_fit> fit_time(const state& start, const hit_list& hits, const particle& particle,
                                   const tracker_kalman& kalman, const time_fit_settings& settings) {
    if (hits.size() <= state::s_dim) {
      return std::nullopt;
    }
    auto const first = choose_sides(start, hits, particle, kalman, settings);
    if (!first) {
      return std::nullopt;
    }
    auto const fitted = improve(*first, hits, particle, kalman, settings.prior_qop);
    if (!fitted || std::abs(fitted->qop()) * settings.min_momentum > std::abs(particle.charge)) {
      return std::nullopt;
    }
    auto const wires = linearise(*fitted, hits, particle, kalman);
    if (!wires) {
      return std::nullopt;
    }
    int const ndf = static_cast<int>(hits.size()) - static_cast<int>(state::s_dim);
    return time_fit{*fitted, chi2_of(*wires, state::vector_t()), ndf};
  }

} // namespace sand::tracker
