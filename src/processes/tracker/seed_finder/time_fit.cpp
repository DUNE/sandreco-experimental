#include "time_fit.hpp"

#include <Math/CholeskyDecomp.h>

#include <algorithm>
#include <cmath>
#include <utility>

namespace sand::tracker {

  namespace {

    using hit_list = std::vector<const kalman::located_hit*>;

    /// The side of a wire on which the particle passed, with the values of tracker_kalman::expected_tdc()
    enum class side : int { left = -1, right = +1 };

    /// The signal expected from a wire if the particle passed on one side, against the measured one
    struct signal_on_side {
      double residual;             ///< Measured TDC - expected TDC [ns]
      state::vector_t derivatives; ///< Of the expected TDC, with respect to the state
    };

    /// The signal of a wire, for both sides
    struct wire_signal {
      signal_on_side left;
      signal_on_side right;
      double variance; ///< Of the measured TDC [ns^2]

      const signal_on_side& on(side s) const { return s == side::left ? left : right; }
    };

    /// The state that agrees best with the signals, for one choice of sides
    struct solution {
      std::vector<side> sides;    ///< One for each wire
      state::vector_t correction; ///< Solution - starting state
      double chi2;
    };

    // The steps of fit_time(), defined below in this order

    /// The start with a time near the signals. The signals are linear in the time, so any time is a good start: a near
    /// one avoids large numbers.
    state with_time_near_signals(const state& start, const hit_list& hits);

    /// The signals of the wires expected for a state, or nothing if it does not reach a wire
    std::optional<std::vector<wire_signal>> expected_signals(const state& from, const hit_list& hits,
                                                             const particle& particle, const tracker_kalman& kalman);

    /// The solutions of all the choices of sides, without those that have none
    std::vector<solution> solve_all_side_choices(const std::vector<wire_signal>& signals, double start_qop,
                                                 double prior_qop);

    /// The first one with the smallest chi2, or null without solutions
    const solution* smallest_chi2(const std::vector<solution>& solutions);

    /// The state of a solution, with its covariance, after a second step with the same sides: the signals are not
    /// exactly linear in the state
    std::optional<state> solve_again(const state& start, const solution& best, const hit_list& hits,
                                     const particle& particle, const tracker_kalman& kalman, double prior_qop);

    bool is_below_momentum(const state& s, const particle& particle, double min_momentum) {
      return std::abs(s.qop()) * min_momentum > std::abs(particle.charge);
    }

    /// Add to the covariance the difference between the best solution and another one that is almost as good and has a
    /// time within the limits
    void add_ambiguity(state::sym_matrix_t& covariance, const std::vector<solution>& solutions, const solution& best,
                       double start_time, const time_limits& limits, double ambiguity_chi2);

    /// The chi2 of the signals after a correction of the state
    double chi2_of(const std::vector<wire_signal>& signals, const state::vector_t& correction);

  } // namespace

  std::optional<time_fit> fit_time(const state& start, const hit_list& hits, const particle& particle,
                                   const tracker_kalman& kalman, const time_limits& limits,
                                   const time_fit_settings& settings) {
    if (hits.size() <= state::s_dim) {
      return std::nullopt;
    }
    auto const near_start = with_time_near_signals(start, hits);
    auto const signals    = expected_signals(near_start, hits, particle, kalman);
    if (!signals) {
      return std::nullopt;
    }
    auto const solutions = solve_all_side_choices(*signals, near_start.qop(), settings.prior_qop);
    auto const* best     = smallest_chi2(solutions);
    if (!best) {
      return std::nullopt;
    }
    auto refined = solve_again(near_start, *best, hits, particle, kalman, settings.prior_qop);
    if (!refined || is_below_momentum(*refined, particle, settings.min_momentum)) {
      return std::nullopt;
    }
    add_ambiguity(refined->cov, solutions, *best, near_start.t(), limits, settings.ambiguity_chi2);
    auto const refined_signals = expected_signals(*refined, hits, particle, kalman);
    if (!refined_signals) {
      return std::nullopt;
    }
    state::vector_t const no_correction;
    int const ndf = static_cast<int>(hits.size()) - static_cast<int>(state::s_dim);
    return time_fit{*refined, chi2_of(*refined_signals, no_correction), ndf};
  }

  namespace {

    // ---- with_time_near_signals()

    state with_time_near_signals(const state& start, const hit_list& hits) {
      state near_start         = start;
      near_start.par[state::T] = hits.front()->tdc;
      return near_start;
    }

    // ---- expected_signals()

    signal_on_side expected_signal(const kalman::propagation& at_wire, const kalman::located_hit& hit, side s,
                                   const tracker_kalman& kalman) {
      auto const expected = kalman.expected_tdc(at_wire.state, *hit.wire, static_cast<int>(s));
      return {hit.tdc - expected.value, expected.derivatives * at_wire.jacobian};
    }

    std::optional<std::vector<wire_signal>> expected_signals(const state& from, const hit_list& hits,
                                                             const particle& particle, const tracker_kalman& kalman) {
      std::vector<wire_signal> signals;
      auto const& material = kalman.propagation().material;
      for (auto const* hit : hits) {
        double const z       = hit->wire->z();
        double const lengths = material.radiation_lengths(from.position(), from.direction(), z);
        auto const at_wire   = kalman.propagate_to_plane(from, z, particle, lengths);
        if (!at_wire) {
          return std::nullopt;
        }
        double const sigma = hit->calibration.time_resolution;
        signals.push_back({expected_signal(*at_wire, *hit, side::left, kalman),
                           expected_signal(*at_wire, *hit, side::right, kalman), sigma * sigma});
      }
      return signals;
    }

    // ---- solve_all_side_choices()

    /// The linear equations of a least squares: matrix * correction = gradient
    struct normal_equations {
      state::sym_matrix_t matrix;
      state::vector_t gradient;
    };

    /// The sides of the first wires, with the equations of their signals
    struct side_choice {
      std::vector<side> sides;
      normal_equations equations;
    };

    /// The equations without wires: q/p of the solution is 0 within prior_qop
    normal_equations prior_equations(double start_qop, double prior_qop) {
      double const weight = 1. / (prior_qop * prior_qop);
      normal_equations equations;
      equations.matrix(state::QOP, state::QOP) = weight;
      equations.gradient[state::QOP]           = -weight * start_qop;
      return equations;
    }

    void add_signal(normal_equations& equations, const signal_on_side& signal, double variance) {
      auto const& derivatives = signal.derivatives;
      for (unsigned int row = 0; row < state::s_dim; ++row) {
        double const weighted = derivatives[row] / variance;
        equations.gradient[row] += weighted * signal.residual;
        for (unsigned int column = 0; column <= row; ++column) {
          equations.matrix(row, column) += weighted * derivatives[column];
        }
      }
    }

    side_choice with_next_wire(side_choice choice, const wire_signal& signal, side s) {
      choice.sides.push_back(s);
      add_signal(choice.equations, signal.on(s), signal.variance);
      return choice;
    }

    /// Built one wire at a time: the choices with the same first wires share the sums of their equations. The order
    /// decides between two choices with equal chi2: the first is kept, left at the last wire where they differ.
    std::vector<side_choice> all_side_choices(const std::vector<wire_signal>& signals, const normal_equations& prior) {
      std::vector<side_choice> choices{{{}, prior}};
      for (auto const& signal : signals) {
        std::vector<side_choice> longer;
        for (side s : {side::left, side::right}) {
          for (auto const& choice : choices) {
            longer.push_back(with_next_wire(choice, signal, s));
          }
        }
        choices = std::move(longer);
      }
      return choices;
    }

    std::vector<solution> solve_all_side_choices(const std::vector<wire_signal>& signals, double start_qop,
                                                 double prior_qop) {
      std::vector<solution> solutions;
      for (auto const& choice : all_side_choices(signals, prior_equations(start_qop, prior_qop))) {
        ROOT::Math::CholeskyDecomp<double, state::s_dim> const decomposition(choice.equations.matrix);
        auto correction = choice.equations.gradient; // Solve() replaces it with the solution
        if (decomposition.Solve(correction)) {
          solutions.push_back({choice.sides, correction, chi2_of(signals, correction)});
        }
      }
      return solutions;
    }

    // ---- smallest_chi2()

    const solution* smallest_chi2(const std::vector<solution>& solutions) {
      const solution* best = nullptr;
      for (auto const& candidate : solutions) {
        if (!best || candidate.chi2 < best->chi2) {
          best = &candidate;
        }
      }
      return best;
    }

    // ---- solve_again()

    std::optional<state> solve_again(const state& start, const solution& best, const hit_list& hits,
                                     const particle& particle, const tracker_kalman& kalman, double prior_qop) {
      state refined = start;
      refined.par += best.correction;
      auto const signals = expected_signals(refined, hits, particle, kalman);
      if (!signals) {
        return std::nullopt;
      }
      auto equations = prior_equations(refined.qop(), prior_qop);
      for (std::size_t wire = 0; wire < signals->size(); ++wire) {
        auto const& signal = (*signals)[wire];
        add_signal(equations, signal.on(best.sides[wire]), signal.variance);
      }
      if (!equations.matrix.InvertChol()) {
        return std::nullopt;
      }
      refined.cov = equations.matrix; // the inverse
      refined.par += refined.cov * equations.gradient;
      return refined;
    }

    // ---- add_ambiguity()

    /// Among the solutions almost as good as the best one and with a time within the limits, the difference of the one
    /// with the most different time; zero if there is no other
    state::vector_t largest_difference(const std::vector<solution>& solutions, const solution& best, double start_time,
                                       const time_limits& limits, double ambiguity_chi2) {
      state::vector_t largest;
      for (auto const& other : solutions) {
        bool const almost_as_good        = other.chi2 - best.chi2 <= ambiguity_chi2;
        bool const possible_time         = limits.contain(start_time + other.correction[state::T]);
        state::vector_t const difference = other.correction - best.correction;
        if (almost_as_good && possible_time && std::abs(difference[state::T]) > std::abs(largest[state::T])) {
          largest = difference;
        }
      }
      return largest;
    }

    void add_ambiguity(state::sym_matrix_t& covariance, const std::vector<solution>& solutions, const solution& best,
                       double start_time, const time_limits& limits, double ambiguity_chi2) {
      auto const difference = largest_difference(solutions, best, start_time, limits, ambiguity_chi2);
      for (unsigned int row = 0; row < state::s_dim; ++row) {
        for (unsigned int column = 0; column <= row; ++column) {
          covariance(row, column) += difference[row] * difference[column];
        }
      }
    }

    // ---- chi2_of()

    double residual_after(const state::vector_t& correction, const signal_on_side& signal) {
      return signal.residual - ROOT::Math::Dot(signal.derivatives, correction);
    }

    double chi2_of(const std::vector<wire_signal>& signals, const state::vector_t& correction) {
      double chi2 = 0.;
      for (auto const& signal : signals) {
        // A distance is never negative: the expected signal is the later of the two, with the smaller residual
        double const residual =
            std::min(residual_after(correction, signal.left), residual_after(correction, signal.right));
        chi2 += residual * residual / signal.variance;
      }
      return chi2;
    }

  } // namespace

} // namespace sand::tracker
