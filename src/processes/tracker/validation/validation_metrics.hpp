#pragma once

#include <mc_truth/mc_truth.hpp>

#include <tracker/seed.h>
#include <tracker/track.h>

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

/**
 * @file validation_metrics.hpp
 * @brief The definitions of the validation of the track reconstruction against the Monte Carlo truth, as functions of
 *        plain inputs: association of a track with a true particle, matched, clone and fake tracks, reconstructable
 *        particles, the comparison of the state at the start of a track with the truth, the left-right side of a wire
 *        and the statistics of the summary.
 *
 * Used by the module sand::tracker::tracker_validation (src/processes/tracker/validation) and checked by the
 * standalone test tracker_validation on constructed cases. The definitions are those of docs/tracker/validation.md.
 * For validation only: these functions read the Monte Carlo truth (sand_tracker_mc_truth), and no reconstruction
 * component may use them (ctest mc_truth_boundary).
 */

namespace sand::tracker::validation {

  /// A quiet NaN
  inline constexpr double s_nan = std::numeric_limits<double>::quiet_NaN();

  /**
   * @brief The true particle of a track: the owner of the largest number of its hits.
   *
   * The hits of a track are its distinct digits (a digit enters a site twice, once per side, and counts once). A digit
   * counts for its owner only (sand::tracker::mc_truth::digit_truth::owner, the particle that set its TDC), even if it
   * is shared with other particles; a digit without an owner counts in the hits only.
   */
  struct association {
    int particle{mc_truth::no_particle}; ///< Track id of the owner of the most hits; no_particle if no hit has an owner
    std::size_t hits{0};                 ///< Distinct digits of the track
    std::size_t owned{0};                ///< Of them, those owned by particle
    double purity{s_nan};                ///< owned / hits; NaN for a track without hits
    bool matched{false};                 ///< purity >= the threshold of associate()
  };

  /**
   * @brief Associate a track with the true particle that owns the largest number of its hits.
   * @param digits     Distinct positions in the digit collection of the hits of the track (distinct_digits())
   * @param truth      Truth of every digit of the collection (sand::tracker::mc_truth::event_truth::digits)
   * @param min_purity Least purity of a matched track, in (0, 1]
   * @return The particle with the most owned hits; among equal counts the lowest track id. Matched if its purity is at
   *         least min_purity
   * @throws std::out_of_range if a position is not below truth.size()
   */
  association associate(const std::vector<std::size_t>& digits,
                        const std::vector<sand::tracker::mc_truth::digit_truth>& truth, double min_purity);

  /**
   * @brief The distinct hit keys of a track, in the order of their first appearance (sites along the motion).
   * @param t The track
   * @return The values of sand::tracker::track::hit_on_track::hit, each once
   */
  std::vector<std::size_t> distinct_hits(const sand::tracker::track& t);

  /// Class of a track with respect to the true particles of its event
  enum class track_class : int {
    matched = 0, ///< The primary match of its particle
    clone   = 1, ///< Matched to a particle that has a better primary match
    fake    = 2, ///< No particle reaches the purity threshold
  };

  /**
   * @brief Classify the tracks of one event: matched, clone or fake.
   *
   * Among the matched tracks of one particle, the primary match is the one with the highest purity, then the most owned
   * hits, then the first in the collection; the others are clones. A track that is not matched is a fake.
   *
   * @param assoc Association of each track of the event, in the order of the collection
   * @return The class of each track, in the same order
   */
  std::vector<track_class> classify(const std::vector<association>& assoc);

  /// The value of a count setting that is not set: 0, below the range of each (>= 1)
  inline constexpr std::size_t s_unset_count = 0;

  /**
   * @brief Cuts of a reconstructable true particle: the denominator of the efficiency.
   *
   * No defaults: the members start not set (s_unset_count), which fails check(), and come from the keys
   * reconstructable.min_hits and reconstructable.min_stations_with_digits of the validation modules.
   */
  struct reconstructable_cut {
    std::size_t min_hits{s_unset_count}; ///< Least number of digits owned by the particle, >= 1
    /// Least number of tracker stations with a digit owned by the particle, >= 1
    std::size_t min_stations_with_digits{s_unset_count};
  };

  /**
   * @brief The first problem of the cuts: a value below 1 (s_unset_count included). The message names the keys of
   *        the validation modules.
   * @return Nothing if the cuts are valid
   */
  std::optional<std::string> check(const reconstructable_cut& cut);

  /**
   * @brief Whether a true particle is reconstructable: charged, with at least cut.min_hits owned digits in at least
   *        cut.min_stations_with_digits stations.
   * @param charge   Charge of the particle [e]
   * @param hits     Digits owned by the particle
   * @param stations_with_digits Stations with a digit owned by the particle
   * @param cut      The cuts
   * @pre cut passes check(): its owner, the module or the global that reads the configuration, checks it there
   */
  bool reconstructable(double charge, std::size_t hits, std::size_t stations_with_digits,
                       const reconstructable_cut& cut);

  /// The state of a fitted site against the true state of the particle on the same plane.
  struct state_comparison {
    double dp_over_p{s_nan}; ///< (p_fit - p_true) / p_true
    std::array<double, sand::tracker::track::state_size> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan}; ///< Pulls
    /// Fit minus true, in the order of sand::tracker::track::state_index: x, y [mm], tx, ty, q/p [1/MeV], t [ns]
    std::array<double, sand::tracker::track::state_size> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
  };

  /**
   * @brief Compare a fitted site with the true state on its plane.
   *
   * p_fit = |charge| / |q/p| of the site; the residual of parameter k is fit_k - true_k and its pull the residual over
   * sqrt(C_kk), with the stored covariance, in the order of sand::tracker::track::state_index (x, y, tx, ty, q/p, t).
   * A pull is NaN if its variance is not positive.
   *
   * @param s      The fitted site
   * @param truth  The true state of the particle on the plane of the site
   * @param charge Charge of the particle [e]
   */
  state_comparison compare_state(const sand::tracker::track::site& s,
                                 const sand::tracker::mc_truth::plane_crossing& truth, double charge);

  /// The state of a seed against the true state of the particle on the seed plane.
  struct seed_comparison {
    /// Seed minus true, in the order of sand::tracker::track::state_index: x, y [mm], tx, ty, q/p [1/MeV], t [ns]
    std::array<double, sand::tracker::track::state_size> residuals{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    /// residuals / sqrt(C_kk), with the covariance of the seed; NaN where the variance is not positive
    std::array<double, sand::tracker::track::state_size> pulls{s_nan, s_nan, s_nan, s_nan, s_nan, s_nan};
    double dp_over_p{s_nan};    ///< (p_seed - p_true) / p_true, p_seed = |charge| / |q/p|; +inf for q/p = 0
    bool charge_correct{false}; ///< The sign of the q/p of the seed is that of the true q/p (false for q/p = 0)
  };

  /**
   * @brief Compare a seed with the true state on its plane.
   * @param s      The seed
   * @param truth  The true state of the particle on the plane of the seed
   * @param charge Charge of the particle [e]
   */
  seed_comparison compare_seed(const sand::tracker::seed& s, const sand::tracker::mc_truth::plane_crossing& truth,
                               double charge);

  /**
   * @brief Comparison of the q/p of a hypothesis summary with the truth.
   * @param h      The summary: q/p and its standard deviation on the first site along the motion
   * @param truth  True state of the particle on that plane
   * @param charge Charge of the particle [e]
   * @return dp_over_p from |charge| / |h.qop| and the pull of q/p, (h.qop - q/p_true) / h.qop_sigma, at position QOP;
   *         the other pulls are NaN
   */
  state_comparison compare_hypothesis(const sand::tracker::track::hypothesis_fit& h,
                                      const sand::tracker::mc_truth::plane_crossing& truth, double charge);

  /**
   * @brief The side of a wire on which a straight line passes, with the sign convention of the Kalman library: +1 if
   *        n . (P - W0) >= 0, -1 otherwise, with n = z x u, u the unit vector of the wire from head to tail projected
   *        on the plane, P the point of the line on the plane of the wire and W0 the head of the wire.
   *
   * The sign of the distance of closest approach of sand::tracker::kalman::wire_time() (the side +1 is
   * sand::tracker::track::wire_side::left).
   *
   * @param x, y   Position of the line on the plane of the wire [mm]
   * @param head_x, head_y Head of the wire [mm]
   * @param ux, uy Unit vector of the wire, from head to tail, on the plane
   */
  int true_side(double x, double y, double head_x, double head_y, double ux, double uy);

  /**
   * @brief Of the two candidates of a digit (its two sides), whether the one with the larger DAF weight is on the true
   *        side. Equal weights are not a choice: false.
   */
  bool side_correct(const sand::tracker::track::hit_on_track& a, const sand::tracker::track::hit_on_track& b,
                    int true_side);

  /// Robust centre and width of a sample: mean and rms iterated within k rms (core()).
  struct core_statistics {
    double mean{s_nan};  ///< Core mean
    double sigma{s_nan}; ///< Core rms
    std::size_t n{0};    ///< Finite values of the sample
  };

  /**
   * @brief Core mean and rms of a sample, as in the studies of docs/kalman/validation.md.
   *
   * Start from the mean and rms of the finite values; then, up to iterations times, the mean and rms of the values
   * with |x - mean| < k rms, stopping early if fewer than two remain. Fewer than two finite values give NaN.
   */
  core_statistics core(const std::vector<double>& values, double k = 3., int iterations = 10);

  /**
   * @brief Quantile of the finite values of a sample, linearly interpolated between order statistics (the default
   *        of numpy.quantile): position p (n - 1) in the sorted values. NaN for an empty sample.
   * @param values The sample, in any order
   * @param p      Probability in [0, 1]
   */
  double quantile(std::vector<double> values, double p);

  /// Fraction of the finite values with |x| > limit; NaN for an empty sample
  double tail_fraction(const std::vector<double>& values, double limit);

  /**
   * @brief Fraction of the energy of a particle lost between two points of its motion: (E_a - E_b) / E_a, with
   *        E = sqrt(p^2 + m^2).
   * @param p_a, p_b |p| at the two points [MeV]
   * @param mass     Mass of the particle [MeV]
   */
  double energy_loss_fraction(double p_a, double p_b, double mass);

  /// A photon emitted by a particle: the start of its trajectory
  struct emitted_photon {
    double time;   ///< Time of emission [ns]
    double energy; ///< Energy [MeV]
  };

  /**
   * @brief Fraction of the energy of a particle radiated in photons between two times of its motion.
   *
   * The sum of the energies of the photons emitted in [t_a, t_b] with energy at least threshold, over energy_a. With
   * edep-sim the photon daughters of a particle are complete above its gamma threshold only (10 MeV by default):
   * below it a photon is kept only if one of its descendants left a recorded deposit (docs/tracker/validation.md,
   * section "Electrons").
   *
   * @param photons   Photon daughters of the particle
   * @param t_a, t_b  Time window [ns], t_a <= t_b
   * @param threshold Least energy of a photon that counts [MeV]
   * @param energy_a  Energy of the particle at t_a [MeV]
   * @return The fraction; NaN if energy_a is not positive or a bound is NaN
   */
  double radiated_fraction(const std::vector<emitted_photon>& photons, double t_a, double t_b, double threshold,
                           double energy_a);

} // namespace sand::tracker::validation
