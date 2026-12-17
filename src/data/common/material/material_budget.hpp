#pragma once

#include <material/material_properties.hpp>

#include <common/sand.h>

#include <memory>
#include <string>
#include <vector>

/**
 * @file material_budget.hpp
 * @brief Material crossed by a track between two planes: the provider sand::material_budget, its lookup object for
 *        one caller sand::material_probe, and the fixed list of layers sand::fixed_material_budget.
 *
 * The material does not know the state of a track fit: a query gives a position, the slopes, the direction of
 * motion along z and the target plane. Positions in mm in the global frame of the geometry.
 *
 * See src/data/common/material/README.md.
 */

namespace sand {

  /**
   * @brief Whether a layer centre belongs to the propagation from z_from to z_to, with the convention of
   * sand::material_budget::crossed_layers().
   * @param z_layer   Layer centre [mm]
   * @param z_from    Starting plane [mm]
   * @param z_to      Target plane [mm]
   * @param direction Direction of motion along z: +1 or -1
   * @return true if z_layer is in (lo, hi] for direction = +1, in [lo, hi) for direction = -1, with lo and hi the
   *         smaller and larger of z_from and z_to; false if z_from == z_to.
   */
  bool layer_in_interval(double z_layer, double z_from, double z_to, int direction);

  /**
   * @brief Source of the material crossed by a track between two planes perpendicular to z, shared by all its callers
   * and immutable after construction.
   *
   * Callers do not query the budget directly: each keeps a sand::material_probe bound to it, which holds its lookup
   * state (see make_lookup_state()).
   *
   * \par Implementations
   * sand::fixed_material_budget, a constant list of layers, has no lookup state. An implementation that walks the
   * geometry needs a navigator, whose state changes at every query; it gives it to each caller through
   * make_lookup_state(), so that the budget itself stays const and can be shared.
   */
  class material_budget {
   public:
    /**
     * @brief Lookup state of one caller, made by make_lookup_state() and held by a sand::material_probe.
     *
     * Each implementation derives its own (for example a navigator, a cache) and casts the pointer it receives in
     * crossed_layers().
     */
    struct lookup_state {
      virtual ~lookup_state(); ///< Virtual: the state is held through a pointer to lookup_state
    };

    /**
     * @name Construction
     * Not copyable: a probe refers to the budget it is bound to, and a copy through the base class would slice it.
     * @{
     */
    virtual ~material_budget(); ///< Virtual: the budget is held through a pointer to material_budget
    material_budget(const material_budget&)             = delete;
    material_budget& operator= (const material_budget&) = delete;
    /// @}

    /**
     * @brief Lookup state for one new caller.
     * @return The state, or nullptr for an implementation without state (the default)
     */
    virtual std::unique_ptr<lookup_state> make_lookup_state() const;

    /**
     * @brief Layers crossed between the plane of position and z_target.
     * @param st        Lookup state of the caller, as made by make_lookup_state() (nullptr if it made none)
     * @param position  Starting position [mm], global frame; implementations that walk the geometry also use x and y
     * @param tx, ty    Slopes dx/dz and dy/dz at the starting position
     * @param direction Direction of motion along z: +1 or -1
     * @param z_target  Target plane [mm]
     * @return The layers whose centre lies between position.z() and z_target, ordered from position.z() towards
     *         z_target (empty if z_target == position.z()). The interval is half-open according to the direction of
     *         motion: with lo and hi the smaller and larger of position.z() and z_target, it is (lo, hi] for
     *         direction = +1 and [lo, hi) for direction = -1 (see layer_in_interval()).
     *
     * A layer whose centre lies on a plane belongs to the segment that reaches that plane along the motion, so a
     * position on a plane is always physically downstream of the material on it, whichever way it was propagated.
     * When propagating along the motion (forward filter) a layer on the starting plane is excluded and one on the
     * target plane included; against the motion (backward fit) it is the other way round. A propagation and its
     * reverse therefore cross the same layers, and no layer is counted twice.
     */
    virtual std::vector<material_layer> crossed_layers(lookup_state* st, const pos_3d& position, double tx, double ty,
                                                       int direction, double z_target) const = 0;

    /**
     * @brief Radiation lengths (x/X0) crossed along a straight line from the plane of position to z_target.
     * @param st        Lookup state of the caller, as in crossed_layers()
     * @param position  Start of the line [mm], global frame: the line starts on the plane z = position.z(), as in
     *                  crossed_layers()
     * @param tx, ty    Slopes dx/dz and dy/dz of the line
     * @param direction Direction of motion along z: +1 or -1. It selects the half-open interval of crossed_layers(),
     *                  so the result does not depend on which of the two planes is the start
     * @param z_target  End plane [mm]
     * @return Sum over the layers crossed between position.z() and z_target of L / X0, with L = thickness *
     *         sqrt(1 + tx^2 + ty^2), the path length along the line [X0]; zero if no layer is crossed or if
     *         z_target == position.z().
     *
     * The base implementation queries crossed_layers() once with the same arguments, so every model has it. A model
     * that walks the geometry may override it, for example to sum the volumes along the line without making layers.
     * The layers on the two planes are counted as in crossed_layers(): along the motion the one on the upstream plane
     * is excluded and the one on the downstream plane included, whichever of the two planes is the start.
     */
    virtual double radiation_lengths(lookup_state* st, const pos_3d& position, double tx, double ty, int direction,
                                     double z_target) const;

    /// One-line description of the budget, for the log
    virtual std::string description() const = 0;

   protected:
    /// For the derived classes (see Construction above)
    material_budget() = default;
  };

  /**
   * @brief Material lookup for one caller, bound to a sand::material_budget and kept by the caller.
   *
   * \par Why a probe
   * The budget is shared by all its callers and is immutable. An implementation that walks the geometry has a
   * navigator, whose state changes at every query, so it cannot live in the shared budget: it lives in the probe,
   * which the budget makes with make_lookup_state() when the probe is bound. For an implementation without state
   * (sand::fixed_material_budget) the probe simply forwards the query. Code written with a probe does not change when
   * such an implementation arrives.
   *
   * \par Threads
   * One probe per caller and per thread: a probe must not be used from several threads at once. Keep to this rule
   * even if a probe has no state today.
   *
   * \par Lifetime
   * A probe refers to the budget it is bound to and must not outlive it. A default-constructed or moved-from probe is
   * unbound: crossed_layers() throws and operator bool returns false.
   *
   * ```cpp
   * sand::fixed_material_budget const budget(layers); // or the material of the job
   * sand::material_probe probe(budget);               // one per caller, kept across queries
   * auto const crossed = probe.crossed_layers(position, tx, ty, direction, z_target);
   * ```
   */
  class material_probe {
   public:
    /// Unbound probe, to be assigned from a bound one
    material_probe();

    /**
     * @brief Probe for the budget b, of which it keeps a reference, with its own lookup state
     * (b.make_lookup_state()).
     */
    explicit material_probe(const material_budget& b);

    ~material_probe();

    /// Move; the source is left unbound
    material_probe(material_probe&&) noexcept;
    /// Move assignment; the source is left unbound
    material_probe& operator= (material_probe&&) noexcept;
    material_probe(const material_probe&)             = delete;
    material_probe& operator= (const material_probe&) = delete;

    /**
     * @brief Layers crossed between the plane of position and z_target, with the lookup state of this probe.
     *
     * Arguments and result as sand::material_budget::crossed_layers(). Not const: the lookup state may change.
     * @throws ufw::exception if the probe is unbound
     */
    std::vector<material_layer> crossed_layers(const pos_3d& position, double tx, double ty, int direction,
                                               double z_target);

    /**
     * @brief Radiation lengths (x/X0) crossed along a straight line from the plane of position to z_target, with
     * the lookup state of this probe.
     *
     * Arguments and result as sand::material_budget::radiation_lengths(). Not const: the lookup state may change.
     * @throws ufw::exception if the probe is unbound
     */
    double radiation_lengths(const pos_3d& position, double tx, double ty, int direction, double z_target);

    /// Whether the probe is bound to a budget
    explicit operator bool() const { return m_budget != nullptr; }

   private:
    const material_budget* m_budget = nullptr;              ///< The budget, null if unbound
    std::unique_ptr<material_budget::lookup_state> m_state; ///< Lookup state of this probe, null if none
  };

  /**
   * @brief A fixed list of layers, independent of x, y and of the slopes. Used in tests and for simple setups.
   *
   * It has no lookup state: make_lookup_state() returns nullptr.
   */
  class fixed_material_budget : public material_budget {
   public:
    /// @param layers The layers, in any order.
    explicit fixed_material_budget(std::vector<material_layer> layers);

    /// See material_budget::crossed_layers(). Only position.z(), direction and z_target are used.
    std::vector<material_layer> crossed_layers(lookup_state* st, const pos_3d& position, double tx, double ty,
                                               int direction, double z_target) const override;

    /// "fixed material budget, N layers"
    std::string description() const override;

   private:
    std::vector<material_layer> m_layers; ///< Sorted by increasing z
  };

} // namespace sand
