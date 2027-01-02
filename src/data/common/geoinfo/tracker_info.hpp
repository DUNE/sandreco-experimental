#pragma once

#include <geoinfo/subdetector_info.hpp>

#include <cmath>
#include <limits>
#include <optional>
#include <utility>
#include <string>
#include <unordered_map>
#include <vector>

class TGeoNavigator;
class TGeoNode;

namespace sand {

  /**
   * All positions of wires and stations are in global ND coordinates.
   * North-south refers to the global orientation of SAND.
   * North is towards negative X, or the side of the cavern towards the shaft.
   * Positive Y is up, Positive Z goes with the beam, towards the FD.
   *
   * Wire deflection follows the catenary curve y = a*cosh((x-x_min)/a)-a+y_min
   * x_min and y_min can be determined by direct observation or fit of the lowest measured point.
   * a is by definition the length of wire whose weight is equal in magnitude to the tension at x_min.
   * It must be determined by fit after x,y_min are known, fixing the head and tail coordinates.
   *
   * Wire deflection is a separate catenary between each fixed point, up to s_max_wire_spacers + 1.
   * Fixed arrays are used instead of vectors because the number is small and likely identical for all wires.
   * Should there be wires with fewer spacers, the excess entries are guaranteed to be nan.
   *
   * There is a one to one correspondance between a wire and a readout channel.
   */
  class geoinfo::tracker_info : public subdetector_info {
   public:
    static const std::size_t s_max_wire_spacers = 0;

    struct station;
    struct wire;
    class cell;
    class rectangular_cell; // the shapes of the cells, see geoinfo/cell.hpp
    class circular_cell;

    using wire_ptr  = std::unique_ptr<const wire>;
    using wire_list = std::vector<const wire*>;

    struct wire {
      struct catenary {
        pos_3d minimum;
        double a = NAN; ///< Scale parameter of the catenary [mm]; NAN while the catenary is not set, see actual()
      };

      struct AABB {
        AABB() {};
        AABB(const wire& wire);
        void expand(const AABB& second_aabb);
        bool isOverlapping(const AABB& second_aabb, double epsilon = 0) const;
        pos_3d min_;
        pos_3d max_;
      };

      AABB aabb;

      using catenary_array = std::array<catenary, s_max_wire_spacers + 1>;
      using spacer_array   = std::array<double, s_max_wire_spacers>; ///< The position of each spacer in local X
                                                                     ///< coordinate, starting from north.
      const station* parent;                                         ///< The parent station
      mutable wire_list adjacent_wires;                              ///< The list of adjacent wires.
      ///< The mutable attribute makes the element of a const object modifiable.
      ///< In this case needed because the adjacency can be attributed only once all
      ///< wires are constructed.
      bool is_adjacent(const wire* w) const; ///< Check if the wire is adjecent
      channel_id daq_channel;                ///< The unique daq identifier
      pos_3d head;                           ///< The readout end of the wire
      pos_3d tail;                           ///< The termination end of the wire
      double hv;                             ///< The bias voltage
      double max_radius;                     ///< The maximum drift distance
      catenary_array
          catenaries; ///< Maximum deflection downwards at the centre of the segment between two spacers, north to south
      spacer_array spacers; ///< Horizontal coordinates of wire spacers, north to south
      double angle() const {
        return std::atan2(direction().y(), direction().x());
      } // signed angle w.r.t. horizontal north to south direction
      dir_3d direction() const { return tail - head; } ///< direction pointing towards from head to tail, not normalized
      double length() const { return std::sqrt(direction().Mag2()); } ///< length of the line between
      double z() const { return 0.5 * (head.z() + tail.z()); }        ///< Global z of the midpoint, see @ref plane [mm]
      pos_3d actual(pos_3d) const;
      std::size_t segment(pos_3d x) const;
      std::pair<double, double> closest_approach_segment(const pos_3d&, const pos_3d&) const;
      double closest_approach_segment_distance(const pos_3d&, const pos_3d&) const;
      double closest_approach_point(const pos_3d&) const;
      xform_3d wire_plane_transform() const; /// transform from local wire plane to global coordinates
    };

    /// The part of a line between two points: position + first * direction and position + last * direction, with
    /// first <= last. The two are the same for a single point.
    struct line_part {
      double first;
      double last;
    };

    /**
     * @brief The cell of a wire: the volume whose charge drifts to the wire. It owns its wire.
     *
     * The derived class gives the shape and the dimensions: @ref rectangular_cell for the drift chambers,
     * @ref circular_cell for the straw tubes. Along the wire the cell has no end.
     */
    class cell {
     public:
      explicit cell(wire_ptr sense_wire) : m_sense_wire(std::move(sense_wire)) {}

      virtual ~cell() = default;

      const wire& sense_wire() const { return *m_sense_wire; }

      /**
       * @brief The part of a line inside the cell.
       *
       * If the line misses the cell it gives the point of the line nearest to the cell, with first == last: the
       * answer is never empty. For a rectangle it is the point nearest to one of the corners; if the line is parallel
       * to a side two corners are equally near, and it can be either.
       * @param position  A point of the line, in global coordinates [mm]
       * @param direction The direction of the line; its length can be any but zero
       * @throws std::invalid_argument if the line is parallel to the wire
       */
      virtual line_part part_inside(const pos_3d& position, const dir_3d& direction) const = 0;

     private:
      wire_ptr m_sense_wire;
    };

    enum target_material : uint8_t {
      TRKONLY = 0,
      C3H6    = 1,
      CARBON  = 2,
      NONE    = 255,
    };

    /**
     * @brief A slab of uniform material crossed by a track going along z through a station: its geometry only.
     *
     * Layers are obtained by walking the geometry along z at one (x, y) point of the station: the centre for the
     * drift chambers, halfway between two adjacent wires for the STT, see docs/geoinfo_tracker_materials.md.
     * They describe the material along that line only: where each slab is, how thick it is and what it is made of.
     *
     * The physical properties of the material (density, <Z/A>, mean excitation energy, density effect) are not part
     * of the layer: ask sand::material_table for them with the name in @ref material, which is the key of
     * sand::material_table::at(), see src/data/common/material/README.md. geoinfo does not depend on the material
     * table.
     */
    struct material_layer {
      double z_min;         ///< Upstream face of the layer, global z [mm]
      double z_max;         ///< Downstream face of the layer, global z [mm]
      std::string material; ///< Name of the material in the ROOT geometry, the key of sand::material_table::at()
      /// Radiation length X0 [mm], TGeoMaterial::GetRadLen() as it is. It is the same value that sand::material_table
      /// gives for this material, because both read it from the same TGeoMaterial.
      double radiation_length;

      /// Global z of the centre of the layer [mm].
      double z_center() const { return 0.5 * (z_min + z_max); }

      /// Thickness of the layer along z [mm].
      double thickness() const { return z_max - z_min; }

      /// Thickness of the layer in units of radiation length (dimensionless).
      double x_over_x0() const { return thickness() / radiation_length; }
    };

    struct station {
      pos_3d top_north; ///< Top right (looking towards FD) of the sensitive volume
      pos_3d top_south; ///< Top left (looking towards FD) of the sensitive volume
      pos_3d bottom_south;
      pos_3d bottom_north;
      double thickness;
      /// The cells of this station, each with its wire, sorted top down, north to south
      std::vector<std::unique_ptr<const cell>> cells;
      target_material target;
      dir_3d target_box;     ///< Full size of the target box along global x, y, z [mm], all components positive
      double target_density; ///< Density of the target material [g/cm3]
      std::vector<material_layer> layers; ///< Material crossed along z at the station centre, ordered by z
      tracker_info* parent;
      /// The ID of the station, see get_station_by_ID(): the supermodule of the geo_id of its wires
      /// (geo_id::drift.supermodule, geo_id::stt.supermodule). Unique in the tracker.
      geo_id::supermodule_t supermodule;
      /// The DAQ link of the channels of the wires of this station. Not an identifier of the station: several stations
      /// can share a link.
      channel_id::link_t daq_link;
      /// Index of the station in stations(), set by add_station(); the largest std::size_t for a station of no tracker
      std::size_t index = std::numeric_limits<std::size_t>::max();
      template <typename Func>
      wire_list select(Func&& f) const {
        wire_list wl;
        for (const auto& c : cells) {
          const wire& w = c->sense_wire();
          if (std::forward<Func>(f)(w)) {
            wl.push_back(&w);
          }
        }
        return wl;
      }
      void set_wire_adjacency();

      /// Thickness of the station material in radiation lengths: the sum of x/X0 over @ref layers (dimensionless).
      double radiation_lengths() const;

      /// Global z of the station [mm]: the z of its corners, which drift_info, generic_drift_info and stt_info set
      /// to the centre of the station box. The key of the order along z, see get_station_by_z_order().
      double z() const { return top_north.z(); }
    };

    /**
     * @brief A view of a station: the wires of the station that have the same direction.
     *
     * The direction of a wire is the angle atan2(dy, dx) of wire::direction(), folded into [-pi/2, pi/2). Two wires
     * are in the same view if their directions differ by less than @ref s_view_angle_tolerance, modulo pi. All the
     * wires of a view have the same orientation from head to tail: antiparallel wires are in the same view, and
     * building the tracker fails. This is a geometric grouping, not the planes of the station (see @ref plane): two
     * planes with parallel wires (e.g. two X planes of a generic_drift_info station) are one view, and the index of
     * a view is not the plane number of the geometry (drift_info planes are X = 0, U = 1, V = 2).
     */
    struct view {
      double angle;    ///< Direction of the wires [rad], in [-pi/2, pi/2): that of the first wire of the view
      wire_list wires; ///< The wires of the view, in the order of station::cells
    };

    /**
     * @brief A plane of a station: the wires of the station at one z.
     *
     * Every wire lies in a plane perpendicular to z: its two ends are at the same z within
     * @ref s_plane_z_tolerance, and its z is that of its midpoint. Its length in that plane is not zero, so it has a
     * direction. With the wires of the station in order of z, a wire
     * is in the plane of the previous one if it is within the tolerance of the first wire of that plane, otherwise it
     * starts the next plane. Consecutive planes are separated by more than the tolerance, from the last wire of one
     * to the first wire of the next. All the wires of a plane are in one view, while a view can have several planes.
     * The planes of a station are all upstream of those of the next station along z, separated by more than the
     * tolerance too, so the planes of the stations taken along z are in order of z over the whole tracker.
     * Building the tracker fails otherwise.
     *
     * The planes come from the z of the wires only. The index of a plane is neither the index of a view nor the
     * plane number of the geometry or of the DAQ channel: in stt_info each plane of straws of the geometry has two
     * staggered layers, which are two planes here.
     *
     * A plane has two numbers: its index in planes() of its station, and its position along z in the whole tracker,
     * along_z, which counts the planes of the stations taken along z (get_plane_by_z_order()). Since the planes are in
     * order of z over the stations, along_z is the order of the planes by z.
     */
    struct plane {
      double z;                  ///< Global z of the plane [mm]: the smallest z of its wires
      wire_list wires;           ///< The wires of the plane, in the order of station::cells
      std::size_t station_index; ///< Position along z of the station of the plane, see index_along_z()
      std::size_t along_z;       ///< Position of the plane along z in the tracker, 0 to plane_count() - 1
    };

    /// The place of a wire in the tracker, see place().
    struct wire_place {
      std::size_t station_index; ///< Position along z of the station of the wire, see index_along_z()
      std::size_t view_index;    ///< Index of the view of the wire in views() of its station
      std::size_t plane_index;   ///< Index of the plane of the wire in planes() of its station
      std::size_t plane_along_z; ///< Position along z of the plane of the wire in the tracker, plane::along_z
      /// Identifier of the wire: its running index, 0 to wire_count() - 1, counting the wires of the stations along z
      /// and, inside a station, in the order of station::cells. Stable: the same geometry and configuration give the
      /// same identifier.
      std::size_t wire_index;
    };

    /// Rounding tolerance on the direction of wires that are parallel in the geometry [rad]: two wires are in the
    /// same view if their directions differ by less than this (see @ref view). It absorbs the rounding of the
    /// coordinates of the wire ends; it is not a physical tolerance on the alignment of the wires.
    static constexpr double s_view_angle_tolerance = 1e-6;

    /// Rounding tolerance on the z of wires that are at the same z in the geometry [mm]: the two ends of a wire, and
    /// the wires of a plane (see @ref plane). It absorbs the rounding of the coordinates, whose spacing in double
    /// precision is 4e-12 mm at the z of the tracker, and is far below the distance between two planes (4.33 mm for
    /// the two layers of an STT plane, the smallest). It is not a physical tolerance on the alignment of the wires:
    /// the geometries are ideal, and one with measured wire positions, not perpendicular to z or scattered around
    /// their plane, is rejected; it would need another definition of the planes, not a larger value.
    static constexpr double s_plane_z_tolerance = 1e-6;

    using target_mass_t = std::map<target_material, double>; ///< Target mass [kg] per target material

   protected:
    using station_ptr = std::unique_ptr<const station>; ///< The tracker owns its stations

    struct gas_volume {
      const wire* w = nullptr;
      const station* p;
      std::string gas;
      double gas_pressure;
    };

   public:
    tracker_info(const geoinfo&, const geo_path&, const ufw::config&);

    virtual ~tracker_info();

    using subdetector_info::path;

    /**
     * @brief The stations, in the order of the geometry.
     *
     * The position of a station in this list is station::index. It is not its ID: find a station by its ID with
     * get_station_by_ID(). This is not the order along z either: see get_station_by_z_order().
     */
    const std::vector<station_ptr>& stations() const { return m_stations; }

    /**
     * @brief The station with a station ID, station::supermodule: the supermodule of the geo_id of its wires
     * (geo_id::drift.supermodule, geo_id::stt.supermodule). It is not the DAQ link of the station. A lookup in a table
     * built with the tracker.
     * @throws std::out_of_range if no station has the ID @p id.
     */
    const station* get_station_by_ID(std::size_t id) const;

    /**
     * @brief The station at a position along z: 0 is the most upstream, stations().size() - 1 the most downstream.
     *
     * The stations are ordered by station::z(); stations with the same z keep the order of stations(). A lookup in a
     * table built with the tracker.
     * @throws std::out_of_range if @p index is not less than the number of stations.
     */
    const station* get_station_by_z_order(std::size_t index) const;

    /**
     * @brief The position of a station along z: the inverse of get_station_by_z_order().
     * @throws std::out_of_range if @p s is not a station of this tracker.
     */
    std::size_t index_along_z(const station& s) const;

    /**
     * @brief The views of a station, ordered by view::angle: each wire of the station is in exactly one.
     * @throws std::out_of_range if @p s is not a station of this tracker.
     */
    const std::vector<view>& views(const station& s) const;

    /**
     * @brief The planes of a station, ordered by plane::z, upstream first: each wire of the station is in exactly one.
     * @throws std::out_of_range if @p s is not a station of this tracker.
     */
    const std::vector<plane>& planes(const station& s) const;

    /**
     * @brief The plane at a position along z in the tracker: 0 is the most upstream, plane_count() - 1 the most
     * downstream. The planes of the stations taken along z (get_station_by_z_order()), each station in the order of
     * planes(); plane::along_z is the position. A lookup in a table built with the tracker.
     * @throws std::out_of_range if @p index is not less than plane_count().
     */
    const plane* get_plane_by_z_order(std::size_t index) const;

    /// The number of planes of the tracker, over all stations: plane::along_z is less than this.
    std::size_t plane_count() const { return m_planes_along_z.size(); }

    /**
     * @brief The place of a wire: its station along z, its view, its plane (in its station and along z in the
     * tracker) and its identifier. A lookup in a table built with the tracker.
     * @throws std::out_of_range if @p w is not a wire of this tracker.
     */
    const wire_place& place(const wire& w) const;

    /// The number of wires of the tracker, over all stations: wire_place::wire_index is less than this.
    std::size_t wire_count() const { return m_places.size(); }

    virtual target_mass_t target_masses() const;

    /**
     * @brief The cell of the wire connected to a DAQ channel. It searches the stations.
     * @throws ufw::exception if no wire has the channel
     */
    const cell& cell_at(channel_id) const;

    /// The wire connected to a DAQ channel, the one of cell_at().
    virtual const wire& wire_at(channel_id) const;

    std::pair<const wire*, size_t> closest_wire_in_list(wire_list, pos_3d) const;

   protected:
    /// Adds a station after the last one of stations() and sets its station::index.
    void add_station(std::unique_ptr<station>);

    /**
     * @brief Builds the table of the stations by ID, the order of the stations along z, the views and the planes of
     * each station, the order of the planes along z and the place of each wire. Called once by the constructor of each
     * tracker after its last add_station().
     * @throws std::runtime_error for a geometry error, naming the station and the wire or the plane, if any:
     *   - two stations have the same ID (station::supermodule);
     *   - two wires of the tracker have the same DAQ channel (wire::daq_channel);
     *   - the two ends of a wire are not at the same z within @ref s_plane_z_tolerance, or their z is not finite;
     *   - the two ends of a wire have the same x and y, or one of these is NaN;
     *   - two consecutive planes of a station, or the last plane of a station and the first one of the next station
     *     with wires along z, are not separated by more than @ref s_plane_z_tolerance;
     *   - two wires of a view are antiparallel, head to tail;
     *   - a plane has wires of more than one view.
     */
    void index_stations();

    static std::vector<material_layer> sample_material_layers(TGeoNavigator&, const geo_path&,
                                                              std::optional<std::pair<double, double>> xy = {});

    static void set_target(station&, TGeoNavigator&, const TGeoNode&);

    /// Half of the size along global z of the current volume of the navigator, which must be a box [mm].
    static double half_depth_along_z(const TGeoNavigator&);

    void add_volume(const geo_path&, const gas_volume&);

    template <typename Func>
    void for_each_station(Func&& f) const {
      for (auto& sptr : m_stations) {
        std::forward<Func>(f)(*sptr);
      }
    }

   private:
    std::vector<station_ptr> m_stations;
    std::map<geo_path, gas_volume> m_volumes;
    std::unordered_map<std::size_t, std::size_t> m_index_by_id; ///< Station ID to station::index
    std::vector<std::size_t> m_order_along_z;                   ///< Index along z to station::index
    std::vector<std::size_t> m_index_along_z;                   ///< station::index to index along z
    std::vector<std::vector<view>> m_views;                     ///< The views of each station, by index along z
    std::vector<std::vector<plane>> m_planes;                   ///< The planes of each station, by index along z
    std::vector<const plane*> m_planes_along_z;                 ///< The planes of m_planes, by plane::along_z
    std::unordered_map<const wire*, wire_place> m_places;       ///< See place()
  };

} // namespace sand
