#include "time_fit.hpp"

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
      state::sym_matrix_t covariance;
      double chi2;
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

    /// The correction with the least sum of residual^2 / variance over the wires, with the given sides, plus
    /// (q/p)^2 / prior_qop^2, where q/p is that of the corrected state
    std::optional<solution> solve(const std::vector<linear_wire>& wires, side_bits sides, double qop,
                                  double prior_qop) {
      double const prior_weight = 1. / (prior_qop * prior_qop);
      state::sym_matrix_t normal_matrix;
      state::vector_t gradient;
      normal_matrix(state::QOP, state::QOP) = prior_weight;
      gradient[state::QOP]                  = -prior_weight * qop;
      for (std::size_t i = 0; i < wires.size(); ++i) {
        auto const side = (sides >> i) & 1u;
        auto const& a   = wires[i].derivatives[side];
        for (unsigned int row = 0; row < state::s_dim; ++row) {
          gradient[row] += a[row] * wires[i].residual[side] / wires[i].variance;
          for (unsigned int column = 0; column <= row; ++column) {
            normal_matrix(row, column) += a[row] * a[column] / wires[i].variance;
          }
        }
      }
      if (!normal_matrix.InvertChol()) {
        return std::nullopt;
      }
      state::vector_t const correction = normal_matrix * gradient;
      return solution{correction, normal_matrix, chi2_of(wires, correction)};
    }

    /// The solutions of all the combinations of sides
    std::vector<std::optional<solution>> solve_all(const std::vector<linear_wire>& wires, double qop,
                                                   double prior_qop) {
      std::vector<std::optional<solution>> solutions(std::size_t{1} << wires.size());
      for (side_bits sides = 0; sides < solutions.size(); ++sides) {
        solutions[sides] = solve(wires, sides, qop, prior_qop);
      }
      return solutions;
    }

    /// The sides of the smallest chi2, or nothing without solutions
    std::optional<side_bits> best_sides(const std::vector<std::optional<solution>>& solutions) {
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
    state::vector_t ambiguity(const std::vector<std::optional<solution>>& solutions, const solution& best,
                              double ambiguity_chi2) {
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
      auto const solutions = solve_all(*wires, from.qop(), settings.prior_qop);
      auto const sides     = best_sides(solutions);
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
      auto const second = solve(*wires, first.sides, improved.qop(), prior_qop);
      if (!second) {
        return std::nullopt;
      }
      improved.par += second->correction;
      improved.cov = second->covariance;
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
