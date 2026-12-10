#pragma once

#include <edep_reader/EDEPHit.h>
#include <edep_reader/EDEPTrajectoryPoint.h>

#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <particle_table/particle_table.hpp>

#include <tracker/digi.h>

#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <string_view>
#include <vector>

class EDEPTree;
class EDEPTrajectory;
class TGeoNavigator;

/**
 * @file mc_truth.hpp
 * @brief Monte Carlo truth of the tracker digits and of the charged particles that made them: the owner of each
 *        digit, the hits of each particle along its motion, and its true state on each wire plane it crosses.
 *
 * Library sand_tracker_mc_truth, next to the Kalman library in src/data/tracker. It is the truth of the "ideal
 * pattern recognition" (module sand::tracker::tracker_ideal_tracks) and of the validation of the fitted tracks. It
 * depends on the edep-sim reader, the geometry and the particle table, and not on the Kalman library; the Kalman
 * library does not depend on it.
 *
 * For validation only: the truth does not exist on real data, and no reconstruction component may use this library,
 * directly or through another library. Only the directories of the allow-list (ALLOWED in
 * tests/code_rules/check_mc_truth_boundary.py: tracker_ideal_tracks, the validation of the fitted tracks, tests) may
 * link it or include this header; the ctest mc_truth_boundary checks both.
 *
 * Track ids are those of the edep-sim trajectories (EDEPTrajectory::GetId(), the contributor of the hit segments): in
 * a spill they are the ids of the spill, unique over its interactions.
 *
 * See docs/kalman/usage.md, section "Tracks from the truth".
 */

namespace sand::tracker::mc_truth {

  /// Track id of no particle
  inline constexpr int no_particle = -1;

  /// Largest |z difference| of two wires, or of a wire and a crossing, on the same plane [mm]
  inline constexpr double s_plane_tolerance = 1e-6;

  /**
   * @brief Truth of one digit: the particle that set its TDC, and whether other particles contributed.
   *
   * The TDC of a digit is set by its earliest signal (drift_fast_digi: the earliest arrival time at the readout,
   * smeared): the owner is the particle of the energy deposit of that signal. A digit with signals of more than one
   * particle is shared: the other particles contributed to its ADC, not to its TDC.
   */
  struct digit_truth {
    int owner{no_particle}; ///< Track id of the particle of the earliest signal; no_particle if there is no signal
    /// Id of the energy deposit (EDEPHit::GetId()) of the earliest signal; no_deposit if there is no signal
    std::size_t deposit{no_deposit};
    /// True time of the deposit of the earliest signal on the plane of the wire [ns]: the time of the deposit
    /// segment interpolated at the z of the wire, or at its nearer end if the segment does not reach that z. NaN if
    /// there is no signal
    double time{std::numeric_limits<double>::quiet_NaN()};
    /// Track ids of all the particles with a signal in the digit, the owner first, then increasing
    std::vector<int> particles;

    /// Whether signals of more than one particle are in the digit
    bool shared() const { return particles.size() > 1; }

    /// Value of deposit for a digit without signals
    static constexpr std::size_t no_deposit = std::numeric_limits<std::size_t>::max();
  };

  /**
   * @brief True state of a particle where it crosses a wire plane.
   *
   * Position, slopes and time from the deposit segment of the particle that crosses the plane, linearly interpolated;
   * the magnitude of the momentum from the trajectory points (true_momentum()).
   */
  struct plane_crossing {
    double z{};        ///< Wire plane [mm]
    double x{};        ///< Position on the plane [mm]
    double y{};        ///< Position on the plane [mm]
    double tx{};       ///< Slope dx/dz
    double ty{};       ///< Slope dy/dz
    double p{};        ///< Magnitude of the momentum [MeV]
    double qop{};      ///< Charge over momentum [1/MeV], charge in units of e
    double t{};        ///< Time [ns]
    int direction{+1}; ///< Sign of p_z: +1 or -1
  };

  /// Kind of volume where a trajectory ends (end_volume_kind())
  enum class end_volume {
    outside_tracker, ///< Not inside the tracker envelope
    drift,           ///< A drift cell: its gas or its wires (drift modules; views of the generic stations)
    stt,             ///< A straw tube
    target,          ///< A target (C or C3H6 slab)
    other            ///< Any other volume inside the tracker envelope: frames, mylar, the air of chambers and modules
  };

  /// Truth of one charged particle that owns at least one digit.
  struct particle_truth {
    int track_id{no_particle}; ///< Track id
    int pdg{0};                ///< PDG code, with its sign
    double charge{0};          ///< Charge [e], from the particle table
    /// Positions in the digit collection of the digits it owns, ordered along its motion: by digit_truth::time, then
    /// by position for equal times (digits of one deposit on several wires)
    std::vector<std::size_t> digits;
    /// True state of the particle on the plane of the wire of each of its digits, in the order of digits:
    /// state_on_plane() with the deposit that set the TDC of the digit (digit_truth::deposit). It is the state where
    /// the particle crosses the plane when that deposit crosses it, and the deposit extended in a straight line to the
    /// plane otherwise (the particle starts or ends in the cell, or the plane is at the end of the deposit).
    /// std::nullopt where state_on_plane() gives none
    std::vector<std::optional<plane_crossing>> digit_states;
    /// Every crossing of a wire plane by the particle, in time order; a particle that crosses a plane twice (a loop)
    /// has two crossings with the same z
    std::vector<plane_crossing> crossings;
    bool ends_inelastic{false};  ///< The trajectory ends in a hadronic inelastic interaction (process 4, subtype 121)
    bool ends_at_rest{false};    ///< The trajectory ends with zero momentum and not in a hadronic inelastic interaction
    /// Volume of the last point of the trajectory (end_volume_kind()); outside_tracker if there are no points
    end_volume end{end_volume::outside_tracker};

    /// Whether the last point of the trajectory is inside the tracker envelope: the tracker volume of the geometry
    /// with everything in it, targets, frames and mylar included
    bool ends_in_tracker() const { return end != end_volume::outside_tracker; }

    /// Whether the particle stops in the tracker: it ends at rest (ends_at_rest) inside the tracker envelope
    /// (ends_in_tracker()). A particle that ends in an inelastic interaction, or decays in flight, does not stop
    bool stops_in_tracker() const { return ends_at_rest && ends_in_tracker(); }

    /**
     * @brief The crossing of a plane closest in time to a given time, or nullptr if the particle does not cross it.
     * @param z         Plane [mm]
     * @param time      Time [ns], for example the time of a digit on that plane
     * @param tolerance Largest |z difference| of the same plane [mm]
     */
    const plane_crossing* crossing_at(double z, double time, double tolerance = s_plane_tolerance) const;
  };

  /// Truth of the tracker digits of one event (or spill) and of their particles.
  struct event_truth {
    std::vector<digit_truth> digits;       ///< One per digit, in the order of the digit collection
    std::vector<particle_truth> particles; ///< Charged particles that own at least one digit, by increasing track id

    /// The truth of a particle, or nullptr if it owns no digit or is not a charged particle of the particle table
    const particle_truth* find(int track_id) const;
  };

  /**
   * @brief The z of the wire planes of the tracker, increasing: one per distinct z of the wires.
   *
   * The z of a wire is the mean of the z of its ends, as sand::tracker::kalman::wire_geometry::z(). A wire whose two
   * ends are not on the same z is not on a plane and is skipped. Two z closer than s_plane_tolerance are the same
   * plane, with the smaller z.
   */
  std::vector<double> wire_planes(const sand::geoinfo::tracker_info& tracker);

  /**
   * @brief The truth of a digit.
   * @param d              The digit
   * @param track_of       Track id of the particle of an energy deposit, from its id (the truth index of a signal)
   * @param deposit_time   True time of an energy deposit, from its id
   * @return The owner is the particle of the signal with the earliest arrival time (the lowest deposit id among equal
   *         times); a digit without signals has no owner
   */
  digit_truth make_digit_truth(const sand::tracker::digi& d, const std::function<int(std::size_t)>& track_of,
                               const std::function<double(std::size_t)>& deposit_time);

  /**
   * @brief Digits ordered along the motion of their particle.
   * @param digits Positions of digits in the digit collection
   * @param truth  Truth of every digit of the collection (event_truth::digits)
   * @return The positions ordered by the true time of the deposit (digit_truth::time), the digits with a NaN time
   *         last, then by position for equal times (the digits of one deposit on several wires of a plane)
   */
  std::vector<std::size_t> order_along_motion(std::vector<std::size_t> digits, const std::vector<digit_truth>& truth);

  /**
   * @brief True time of a deposit segment on a plane: its time linearly interpolated at z, the fraction along the
   *        segment clamped to [0, 1] (the nearer end if the segment does not reach z, either end if it is parallel to
   *        the plane).
   */
  double time_at_plane(const EDEPHit& deposit, double z);

  /**
   * @brief Magnitude of the true momentum at a position on the trajectory.
   *
   * The pair of consecutive trajectory points whose chord passes closest to the position is found, and |p| is
   * interpolated linearly along it, by the projection of the position on the chord. If the trajectory ends in a
   * hadronic inelastic interaction (last point process 4, subtype 121), |p| is zero at its last point although the
   * particle reached it with the momentum it had: on the last chord |p| is then extrapolated from its first point with
   * the slope d|p|/ds of the previous chord (constant if there is none), instead of interpolated towards zero.
   *
   * @param points Trajectory points, in step order (EDEPTrajectory::GetTrajectoryPointsVect())
   * @param pos    Position [mm]
   * @return |p| [MeV]; |p| of the only point for one point; NaN if there are no points
   */
  double true_momentum(const std::vector<EDEPTrajectoryPoint>& points, const sand::pos_3d& pos);

  /// Whether the last trajectory point is a hadronic inelastic interaction (process 4, subtype 121)
  bool ends_inelastic(const std::vector<EDEPTrajectoryPoint>& points);

  /// Whether the trajectory ends at rest: the last point has zero momentum and is not a hadronic inelastic interaction
  bool ends_at_rest(const std::vector<EDEPTrajectoryPoint>& points);

  /**
   * @brief True state of a particle on a plane, from one of its deposit segments, as a straight line from its start
   *        to its stop extended if needed.
   *
   * x, y and t linearly interpolated (or extrapolated) at z along the segment, slopes of the segment, direction the
   * sign of its z step, |p| from true_momentum() at that position and q/p = charge / |p|.
   *
   * @param deposit Deposit segment of the particle
   * @param points  Trajectory points of the particle, in step order
   * @param z       Plane [mm]
   * @param charge  Charge of the particle [e]
   * @return The state, or std::nullopt if the segment is parallel to the plane or |p| there is not positive (the
   *         particle is at rest)
   */
  std::optional<plane_crossing> state_on_plane(const EDEPHit& deposit, const std::vector<EDEPTrajectoryPoint>& points,
                                               double z, double charge);

  /**
   * @brief The crossings of wire planes by a particle, from its deposit segments.
   *
   * A segment from A to B (in time) crosses the plane z if z is in [A.z, B.z) along its motion: a plane on the
   * boundary of two consecutive segments is crossed once, by the second. The state on the plane is
   * state_on_plane(); a crossing where |p| is not positive is skipped (the particle is at rest there).
   *
   * @param deposits Deposit segments of the particle, in any order
   * @param points   Trajectory points of the particle, in step order
   * @param planes   z of the wire planes (wire_planes())
   * @param charge   Charge of the particle [e]
   * @return The crossings, in time order
   */
  std::vector<plane_crossing> plane_crossings(const std::vector<EDEPHit>& deposits,
                                              const std::vector<EDEPTrajectoryPoint>& points,
                                              const std::vector<double>& planes, double charge);

  /**
   * @brief The kind of the volume of a point, from the full geometry path of its node.
   *
   * Inside the tracker envelope if the path contains tracker_path as a sequence of whole nodes (preceded by '/' or at
   * the start, followed by '/' or at the end): the node of the tracker or one of its descendants. tracker_path may be
   * the full path or the path relative to the root of the geometry, sand::geoinfo::tracker_info::path(); a '/' at its
   * ends is ignored.
   * the kind then comes from the name of the last node of the path: a target if it contains "Target" (C3H6Target_*,
   * CTarget_*) or is a target of a generic station ("_t_"); a drift cell if it contains "DriftModule" (the gas and the
   * wires of a module) or is a view of a generic station ("_v_"); a straw if it contains "Straw"; any other volume
   * inside the envelope otherwise.
   *
   * @param path         Full path of the node of the point, as TGeoNavigator::GetPath() gives it
   * @param tracker_path Path of the tracker volume: tracker_info::path(), or the full path
   */
  end_volume end_volume_kind(std::string_view path, std::string_view tracker_path);

  /**
   * @brief The truth of the digits of the tracker and of their charged particles, for the event of the tree.
   *
   * For each digit, make_digit_truth() with the trajectories and deposits of the tree; the time of a deposit is
   * time_at_plane() at the z of the wire of the digit (the mean of the z of its ends). For each particle that owns a
   * digit and is a charged particle of the particle table: its digits ordered along the motion with their true states,
   * its crossings of the wire planes (plane_crossings() with its deposits in the DRIFT and STT volumes) and how its
   * trajectory ends: the volume of its last point is end_volume_kind() of the node found by the navigator at that
   * point. The particles that are not in the table, or are neutral, are left out (their digits still have them as
   * owner).
   *
   * @param tree      The edep-sim event (sand::edep_reader of the context)
   * @param digits    The tracker digits
   * @param geo       The geometry: the tracker (the wire of each digit, the wire planes) and its path
   * @param navigator A navigator of the geometry of the event (sand::root_tgeomanager::navigator()); its state is
   *                  changed
   * @param table     The particle table: the charge of each particle
   * @throws ufw::exception (sand::geoinfo::tracker_info::wire_at()) if a digit has no wire in the geometry
   */
  event_truth make_event_truth(const EDEPTree& tree, const sand::tracker::digits& digits, const sand::geoinfo& geo,
                               TGeoNavigator& navigator, const sand::particle_table& table);

} // namespace sand::tracker::mc_truth
