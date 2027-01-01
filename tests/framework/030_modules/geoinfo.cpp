#include <geoinfo/cell.hpp>
#include <geoinfo/ecal_info.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/grain_info.hpp>
#include <geoinfo/tracker_info.hpp>
#include <root_tgeomanager/root_tgeomanager.hpp>

#include <ufw/config.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <Geant4/CLHEP/Units/SystemOfUnits.h>

#include <TGeoMaterial.h>
#include <TGeoNavigator.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>

namespace sand::test {

  namespace {

    /// The path of the volume at a point, up to the node with @p name in its name; empty if there is none.
    std::string volume_at(TGeoNavigator& navigator, const pos_3d& point, const std::string& name) {
      navigator.FindNode(point.x(), point.y(), point.z());
      const std::string path = navigator.GetPath();
      const auto position    = path.find(name);
      return position == std::string::npos ? std::string() : path.substr(0, path.find('/', position));
    }

  } // namespace

  class geoinfo : public ufw::process {
   public:
    geoinfo();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    void test_grain(float mm);
    void test_ecal();
    void test_ecal_neighbours(const sand::geoinfo::ecal_info& ecal,
                              const std::vector<sand::geoinfo::ecal_info::cell_id>& cell_ids);
    void test_tracker();
    void test_tracker_materials(const sand::geoinfo::tracker_info& tracker);
    void test_tracker_stations(const sand::geoinfo::tracker_info& tracker);
    void test_tracker_cells(const sand::geoinfo::tracker_info& tracker);

   private:
    std::vector<std::string> m_init;
    std::vector<std::string> m_test;
    /// Optional expectations on the tracker material, from the "tracker_materials" configuration object:
    /// carbon_thickness and c3h6_thickness [mm], target thickness on the test geometry;
    /// carbon_budget [min, max], sum of x/X0 over a graphite station;
    /// non_target_budget [min, max], sum of x/X0 over the layers that are not the target in a graphite station.
    std::optional<double> m_carbon_thickness;
    std::optional<double> m_c3h6_thickness;
    std::optional<std::array<double, 2>> m_carbon_budget;
    std::optional<std::array<double, 2>> m_non_target_budget;
    /// Optional expectations on the stations, from the "tracker_stations" configuration object, see
    /// test_tracker_stations().
    std::optional<ufw::json> m_tracker_stations;
    /// The cells of the tracker, from the "tracker_cells" configuration object, see test_tracker_cells().
    std::optional<ufw::json> m_tracker_cells;
  };

  geoinfo::geoinfo() : process({}, {}) {}

  void geoinfo::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_init = cfg.value("init", std::vector<std::string>());
    m_test = cfg.value("test", std::vector<std::string>());
    if (cfg.contains("tracker_materials")) {
      const auto& tm = cfg.at("tracker_materials");
      if (tm.contains("carbon_thickness")) {
        m_carbon_thickness = tm.at("carbon_thickness").get<double>();
      }
      if (tm.contains("c3h6_thickness")) {
        m_c3h6_thickness = tm.at("c3h6_thickness").get<double>();
      }
      if (tm.contains("carbon_budget")) {
        m_carbon_budget = tm.at("carbon_budget").get<std::array<double, 2>>();
      }
      if (tm.contains("non_target_budget")) {
        m_non_target_budget = tm.at("non_target_budget").get<std::array<double, 2>>();
      }
    }
    if (cfg.contains("tracker_stations")) {
      m_tracker_stations = cfg.at("tracker_stations");
    }
    if (cfg.contains("tracker_cells")) {
      m_tracker_cells = cfg.at("tracker_cells");
    }
  }

  void geoinfo::run() {
    sand::geoinfo& gi = instance<sand::geoinfo>();
    for (auto name : m_init) {
      UFW_INFO("Initializing: {}", name);
      if (name == "grain_3mm" || name == "grain_4mm") {
        gi.grain();
      } else if (name == "ecal") {
        gi.ecal();
      } else if (name == "tracker") {
        gi.tracker();
      }
    }
    for (auto name : m_test) {
      UFW_INFO("Testing: {}", name);
      if (name == "grain_3mm") {
        test_grain(3.0);
      } else if (name == "grain_4mm") {
        test_grain(4.0);
      } else if (name == "ecal") {
        test_ecal();
      } else if (name == "tracker") {
        test_tracker();
      }
    }
  }

  void geoinfo::test_grain(float mm) {
    auto close        = [](double x, double y) { return std::abs(x - y) < 1e-3; };
    auto area         = [](auto r) { return std::abs(r.top - r.bottom) * std::abs(r.right - r.left); };
    sand::geoinfo& gi = instance<sand::geoinfo>();
    // Test that cameras exist and their sipms/holes are the expected size
    double expected_area = 1024 * 2.0 * 2.0;
    for (const auto& lcam : gi.grain().lens_cameras()) {
      UFW_ASSERT(lcam.z_lens > lcam.z_sipm, "Camera {} has the lens behind the sensor", lcam.name);
      double sum = 0.0;
      for (auto r : lcam.sipm_active_areas) {
        sum += area(r);
      }
      UFW_ASSERT(close(sum, expected_area), "Camera {} is not the expected area: {} square mm vs {}", lcam.name, sum,
                 expected_area);
    }
    expected_area = mm == 4.0 ? 1008 * 4.0 * 4.0 : 1024 * 3.0 * 3.0;
    for (const auto& mcam : gi.grain().mask_cameras()) {
      UFW_ASSERT(mcam.z_mask > mcam.z_sipm, "Camera {} has the mask behind the sensor", mcam.name);
      double sum = 0.0;
      for (auto r : mcam.sipm_active_areas) {
        sum += area(r);
      }
      UFW_ASSERT(close(sum, expected_area), "Camera {} is not the expected area: {} square mm vs {}", mcam.name, sum,
                 expected_area);
      sum = 0.0;
      for (auto r : mcam.holes) {
        sum += area(r);
      }
      UFW_ASSERT(close(sum, expected_area / 2.0), "Holes {} are not the expected area: {} square mm vs {}", mcam.name,
                 sum, expected_area / 2.0);
    }
  }

  void geoinfo::test_ecal() {
    sand::geoinfo& gi = instance<sand::geoinfo>();

    const auto& ecal = gi.ecal();
    std::vector<sand::geoinfo::ecal_info::cell_id> cell_ids;

    using face_location = sand::geoinfo::ecal_info::face_location;
    using face_side     = sand::geoinfo::ecal_info::face_side;
    using module_key    = std::pair<sand::geo_id::region_t, uint8_t>;
    using side_pair     = std::pair<face_side, face_side>;

    std::map<module_key, std::map<side_pair, size_t>> ecal_side_recap;
    // key = (region, module), value = map of observed begin/end side pairs
    // Example consistent:
    //   (BARREL, 13) -> { (south, north) : 60 cells }
    // Example inconsistent:
    //   (BARREL, 13) -> { (south, north) : 52 cells, (north, south) : 8 cells }

    constexpr std::array<sand::geo_id::region_t, 3> regions = {
        sand::geo_id::region_t::BARREL, sand::geo_id::region_t::ENDCAP_A, sand::geo_id::region_t::ENDCAP_B};

    for (auto region : regions) {
      const uint8_t n_modules = region == sand::geo_id::region_t::BARREL ? 24 : 32;

      for (uint8_t module = 0; module < n_modules; module++) {
        uint8_t n_columns = 12;

        if (region != sand::geo_id::region_t::BARREL) {
          const auto local_module = uint8_t(module % 16);

          if (local_module < 2) {
            n_columns = 6;
          } else if (local_module > 11) {
            n_columns = 2;
          } else {
            n_columns = 3;
          }
        }

        for (uint8_t row = 0; row < 5; row++) {
          for (uint8_t column = 0; column < n_columns; column++) {
            sand::geoinfo::ecal_info::cell_id cid;
            cid.region        = region;
            cid.module_number = module;
            cid.row           = row;
            cid.column        = column;

            const auto& cell = ecal.at(cid);
            cell_ids.push_back(cid);

            const auto begin_side = cell.side(face_location::begin);
            const auto end_side   = cell.side(face_location::end);

            ecal_side_recap[std::make_pair(region, module)][std::make_pair(begin_side, end_side)] += 1;
          }
        }
      }
    }

    bool ecal_side_convention_ok = true;

    UFW_INFO("================ ECAL BEGIN/END SIDE RECAP ================");

    for (const auto& module_entry : ecal_side_recap) {
      const auto region        = module_entry.first.first;
      const auto module_number = module_entry.first.second;
      const auto& side_counts  = module_entry.second;

      const char* region_label = region == sand::geo_id::region_t::BARREL
                                   ? "BARREL"
                                   : (region == sand::geo_id::region_t::ENDCAP_A ? "ENDCAP_A" : "ENDCAP_B");

      if (side_counts.size() == 1) {
        const auto current_side_pair = side_counts.begin()->first;
        const auto begin_side        = current_side_pair.first;
        const auto end_side          = current_side_pair.second;

        bool valid_opposite_sides = false;

        if (region == sand::geo_id::region_t::BARREL) {
          valid_opposite_sides = (begin_side == face_side::north && end_side == face_side::south)
                              || (begin_side == face_side::south && end_side == face_side::north);
        } else if (region == sand::geo_id::region_t::ENDCAP_A || region == sand::geo_id::region_t::ENDCAP_B) {
          valid_opposite_sides = (begin_side == face_side::down && end_side == face_side::up)
                              || (begin_side == face_side::up && end_side == face_side::down);
        }

        if (valid_opposite_sides) {
          UFW_INFO("Module {} {} has begin = {} and end = {} in all {} cells", region_label, module_number, begin_side,
                   end_side, side_counts.begin()->second);
        } else {
          ecal_side_convention_ok = false;

          UFW_WARN("Module {} {} has inconsistent begin/end side convention: begin = {}, end = {}", region_label,
                   module_number, begin_side, end_side);
        }
      } else {
        ecal_side_convention_ok = false;
        for (const auto& side_count : side_counts) {
          UFW_WARN("Module {} {} has inconsistent begin/end side convention.", region_label, module_number);
          UFW_WARN("   begin = {}, end = {} in {} cells", side_count.first.first, side_count.first.second,
                   side_count.second);
        }
      }
    }

    UFW_INFO("===========================================================");

    UFW_ASSERT(ecal_side_convention_ok,
               "[ECAL SIDE CHECK] At least one ECAL module has inconsistent begin/end side convention");
    test_ecal_neighbours(ecal, cell_ids);
  }

  void geoinfo::test_ecal_neighbours(const sand::geoinfo::ecal_info& ecal,
                                     const std::vector<sand::geoinfo::ecal_info::cell_id>& cell_ids) {
    using ecal_info = sand::geoinfo::ecal_info;
    struct cell_geometry {
      ecal_info::cell_id id;
      pos_3d position;
      double y_min = 0.;
      double y_max = 0.;
      std::vector<uint32_t> neighbours;
    };
    std::vector<cell_geometry> cells;
    cells.reserve(cell_ids.size());
    for (const auto cid : cell_ids) {
      const auto& cell = ecal.at(cid);
      cell_geometry geometry{cid, cell.offset2position(0.)};
      // For endcap cells, find the longest straight section along Y and record its min/max Y coordinates.
      // Check that the straight section exists and is non-zero length. This is used to determine if two endcap cells overlap in Y.
      if (cid.region != geo_id::region_t::BARREL) {
        // offset2position(0.) provides the XZ coordinates used for the endcap distance check.
        // Require the long straight sections to overlap in Y as well, so upper and lower central
        // cells with overlapping XZ projections are not counted as neighbours. Ignore the bends.
        double longest_y = 0.;
        for (const auto& element : cell.element_collection().elements()) {
          if (element->type() != ecal_info::shape_element_type::straight) {
            continue;
          }
          const double begin_y  = element->begin_face().centroid().y();
          const double end_y    = element->end_face().centroid().y();
          const double length_y = std::abs(end_y - begin_y);
          if (length_y > longest_y) {
            longest_y      = length_y;
            geometry.y_min = std::min(begin_y, end_y);
            geometry.y_max = std::max(begin_y, end_y);
          }
        }
        UFW_ASSERT(longest_y > 0., "[ECAL NEIGHBOUR CELLS] Cell {} has no straight section along Y", cid.raw);
      }
      for (const auto neighbour : ecal.neighbours(cid)) {
        UFW_ASSERT(ecal.contains(neighbour), "[ECAL NEIGHBOUR CELLS] Cell {} has invalid neighbour {}", cid.raw,
                   neighbour.raw);
        geometry.neighbours.push_back(neighbour.raw);
      }
      std::sort(geometry.neighbours.begin(), geometry.neighbours.end());
      UFW_ASSERT(std::adjacent_find(geometry.neighbours.begin(), geometry.neighbours.end())
                     == geometry.neighbours.end(),
                 "[ECAL NEIGHBOUR CELLS] Cell {} has duplicate neighbours", cid.raw);
      cells.push_back(std::move(geometry));
    }

    // geometry used for test SAND_opt3_DRIFT1: maximum diagonal distances of adjacent cells are 72.2026 mm (barrel) and 66.1026 mm (endcaps).
    // Cells that are not neighbours are at least 88 mm apart in the relevant projection planes. Expected neighbour check uses geometry, not module/row/column ids.
    constexpr double barrel_distance = 72.36;
    constexpr double endcap_distance = 67.;
    constexpr double y_tolerance     = 1.e-6;
    size_t pairs_checked             = 0;
    for (size_t i = 0; i < cells.size(); ++i) {
      const auto& a     = cells[i];
      const bool barrel = a.id.region == geo_id::region_t::BARREL;
      for (size_t j = i; j < cells.size(); ++j) {
        const auto& b = cells[j];
        // transverse distance is in plane YZ for barrel cells, and in plane XZ for endcap cells.
        const double transverse       = barrel ? a.position.y() - b.position.y() : a.position.x() - b.position.x();
        const double dz               = a.position.z() - b.position.z();
        const double distance_squared = transverse * transverse + dz * dz;
        const double threshold        = barrel ? barrel_distance : endcap_distance;
        // Upper/lower central cells overlap in XZ but have disjoint straight-section Y intervals.
        const bool y_overlap = barrel || std::min(a.y_max, b.y_max) - std::max(a.y_min, b.y_min) > y_tolerance;
        const bool expected  = a.id.region == b.id.region && y_overlap && distance_squared < threshold * threshold;
        const bool forward   = std::binary_search(a.neighbours.begin(), a.neighbours.end(), b.id.raw);
        const bool reverse   = std::binary_search(b.neighbours.begin(), b.neighbours.end(), a.id.raw);
        // Expected == false is expected for all cells that are not neighbours.
        UFW_ASSERT(forward == expected && reverse == expected,
                   "[ECAL NEIGHBOUR CELLS] (region,module,row,column) ({},{},{},{}) <-> ({},{},{},{}): "
                   "expected={}, forward={}, reverse={}, projected distance={} mm",
                   int(a.id.region), int(a.id.module_number), int(a.id.row), int(a.id.column), int(b.id.region),
                   int(b.id.module_number), int(b.id.row), int(b.id.column), expected, forward, reverse,
                   std::sqrt(distance_squared));
        ++pairs_checked;
      }
    }
    UFW_INFO("[ECAL NEIGHBOUR CELLS] Checked {} cells and {} pairs (including self) against geometry distances",
             cells.size(), pairs_checked);
  }

  void geoinfo::test_tracker() {
    sand::geoinfo& gi                          = instance<sand::geoinfo>();
    const sand::geoinfo::tracker_info& tracker = gi.tracker();
    auto targets                               = tracker.target_masses();
    static const char* target_names[]          = {"None", "Plastic", "Carbon", "Undefined"};
    UFW_INFO("Target mass report");
    for (auto& [tgt, mass] : targets) {
      UFW_INFO(" - {}:\t\t{} kg", target_names[tgt > 3 ? 3 : tgt], mass);
      UFW_ASSERT(tgt == sand::geoinfo::tracker_info::TRKONLY || mass > 0, "Target mass {} kg is not positive", mass);
    }
    test_tracker_materials(tracker);
    test_tracker_stations(tracker);
    if (m_tracker_cells) {
      test_tracker_cells(tracker);
    }
  }

  /**
   * @brief Checks the cell of every wire: cell_at() and wire_at() of its channel, its shape, its dimensions.
   *
   * The dimensions are those of the "tracker_cells" configuration object, "half_width" and "half_depth" for
   * rectangular cells or "radius" for circular ones, in mm. The size along z is also compared with the volumes of the
   * geometry: from the middle of the wire, the volume of its view or straw, the one with "volume" in its name, ends
   * there, upstream and downstream. The middle of some wires of the generic drift is in the frame of the station, which
   * has no such volume: they are not compared, and their number must be "wires_outside_the_gas".
   */
  void geoinfo::test_tracker_cells(const sand::geoinfo::tracker_info& tracker) {
    using tracker_info          = sand::geoinfo::tracker_info;
    constexpr double rounding   = 1e-9; // mm
    constexpr double next_to    = 1e-3; // mm, from a face of the volume
    const bool circular         = m_tracker_cells->contains("radius");
    const double size_along_z   = m_tracker_cells->at(circular ? "radius" : "half_depth").get<double>();
    const auto name             = m_tracker_cells->at("volume").get<std::string>();
    auto navigator              = instance<sand::root_tgeomanager>().navigator();
    std::size_t outside_the_gas = 0;
    for (const auto& station : tracker.stations()) {
      for (const auto& c : station->cells) {
        const auto& wire = c->sense_wire();
        UFW_ASSERT(&tracker.cell_at(wire.daq_channel) == c.get(), "cell_at({}) is another cell", wire.daq_channel);
        UFW_ASSERT(&tracker.wire_at(wire.daq_channel) == &wire, "wire_at({}) is another wire", wire.daq_channel);
        if (circular) {
          const auto* cell = dynamic_cast<const tracker_info::circular_cell*>(c.get());
          UFW_ASSERT(cell, "The cell of wire {} is not circular", wire.daq_channel);
          UFW_ASSERT(std::abs(cell->radius() - size_along_z) < rounding, "Wire {}: radius {} mm, expected {} mm",
                     wire.daq_channel, cell->radius(), size_along_z);
        } else {
          const double half_width = m_tracker_cells->at("half_width").get<double>();
          const auto* cell        = dynamic_cast<const tracker_info::rectangular_cell*>(c.get());
          UFW_ASSERT(cell, "The cell of wire {} is not rectangular", wire.daq_channel);
          UFW_ASSERT(std::abs(cell->half_width() - half_width) < rounding
                         && std::abs(cell->half_depth() - size_along_z) < rounding,
                     "Wire {}: half width {} mm, half depth {} mm, expected {} mm and {} mm", wire.daq_channel,
                     cell->half_width(), cell->half_depth(), half_width, size_along_z);
        }
        const sand::pos_3d middle = wire.head + 0.5 * wire.direction();
        const std::string volume  = volume_at(*navigator, middle, name);
        if (volume.empty()) {
          ++outside_the_gas;
          continue;
        }
        for (const double side : {-1., 1.}) {
          const sand::dir_3d inside(0., 0., side * (size_along_z - next_to));
          const sand::dir_3d outside(0., 0., side * (size_along_z + next_to));
          UFW_ASSERT(volume_at(*navigator, middle + inside, name) == volume
                         && volume_at(*navigator, middle + outside, name) != volume,
                     "The volume around wire {} does not end at {} mm from it along z", wire.daq_channel,
                     side * size_along_z);
        }
      }
    }
    const auto expected_outside = m_tracker_cells->at("wires_outside_the_gas").get<std::size_t>();
    UFW_ASSERT(outside_the_gas == expected_outside, "{} wires outside the gas, expected {}", outside_the_gas,
               expected_outside);
    UFW_INFO("[TRACKER CELLS] the cells of {} wires as expected", tracker.wire_count());
  }

  /**
   * @brief Checks the stations by ID, the stations along z, the views and the place of the wires.
   *
   * Always: get_station_by_ID() of the supermodule of each station gives the station, at its index in stations(); the
   * channels of its wires have its DAQ link; get_station_by_z_order() gives every station once, at its
   * index_along_z(); the z of the stations, their material layers and their wires are strictly ordered along z; the views of each station are
   * sorted by angle in [-pi/2, pi/2), distinct beyond the rounding tolerance, and hold every wire of the station
   * once, each within the tolerance of the view angle (modulo pi) and with the orientation head to tail of the others;
   * the planes of each station are separated by more than the rounding tolerance and hold every wire of the station
   * once, both ends at the z of the plane within the tolerance, all in the same direction modulo pi; place() gives the station along z, the view, the plane
   * and a running identifier counting the wires of the stations along z; get_plane_by_z_order() counts the planes of
   * the stations along z in the same way, each plane with its position (plane::along_z, wire_place::plane_along_z)
   * and its station, in increasing z, up to plane_count(); the lookups throw std::out_of_range for a station, a wire
   * of no tracker or a position beyond the last station or plane.
   *
   * With the "tracker_stations" configuration object: "stations_by_id", for each station ID the exact z, the target
   * and the number of wires of the station that get_station_by_ID() returns (references of main before issue 203);
   * "wires", wire_count(); "view_angles" [deg], the view angles of every station, with exceptions in
   * "view_angles_by_id"; "planes_by_target", for the stations of each target, the z of the planes relative to
   * station::z() and the plane number of the DAQ channels (upper 16 bits) of the wires of each plane; "wire_places",
   * the place of wires given by DAQ link and channel.
   */
  void geoinfo::test_tracker_stations(const sand::geoinfo::tracker_info& tracker) {
    using tracker_info   = sand::geoinfo::tracker_info;
    constexpr double tol = tracker_info::s_view_angle_tolerance;
    constexpr double z_tol = tracker_info::s_plane_z_tolerance;
    const auto& stations = tracker.stations();

    // Stations by ID: the ID of a station is its supermodule.
    for (std::size_t i = 0; i != stations.size(); ++i) {
      const tracker_info::station& stat = *stations[i];
      UFW_ASSERT(tracker.get_station_by_ID(stat.supermodule) == &stat, "get_station_by_ID({}) is not stations()[{}]",
                 stat.supermodule, i);
      UFW_ASSERT(stat.index == i, "stations()[{}] has index {}", i, stat.index);
      for (const auto& c : stat.cells) {
        UFW_ASSERT(c->sense_wire().daq_channel.link == stat.daq_link,
                   "A wire of station ID {} has DAQ link {}, the station {}", stat.supermodule,
                   c->sense_wire().daq_channel.link, stat.daq_link);
      }
    }

    // Stations along z.
    std::vector<const tracker_info::station*> along_z;
    for (std::size_t k = 0; k != stations.size(); ++k) {
      along_z.push_back(tracker.get_station_by_z_order(k));
    }
    UFW_ASSERT(along_z.size() == stations.size(), "{} stations along z, {} stations", along_z.size(), stations.size());
    std::set<const tracker_info::station*> seen;
    std::size_t next_wire = 0;
    std::size_t next_plane = 0;
    for (std::size_t k = 0; k != along_z.size(); ++k) {
      const tracker_info::station& stat = *along_z[k];
      UFW_ASSERT(seen.insert(&stat).second, "Station {} along z appears twice", k);
      UFW_ASSERT(tracker.index_along_z(stat) == k, "index_along_z() of station {} along z is {}", k,
                 tracker.index_along_z(stat));
      UFW_ASSERT(stat.z() == stat.top_north.z(), "station::z() is not the z of the corners");
      if (k > 0) {
        const tracker_info::station& prev = *along_z[k - 1];
        UFW_ASSERT(prev.z() < stat.z(), "Stations {} and {} along z: z {} mm, then {} mm", k - 1, k, prev.z(),
                   stat.z());
        UFW_ASSERT(prev.layers.back().z_max <= stat.layers.front().z_min,
                   "Stations {} and {} along z: layers up to z {} mm, then from {} mm", k - 1, k,
                   prev.layers.back().z_max, stat.layers.front().z_min);
        double prev_max = -INFINITY, min = INFINITY;
        for (const auto& c : prev.cells) {
          prev_max = std::max(prev_max, c->sense_wire().z());
        }
        for (const auto& c : stat.cells) {
          min = std::min(min, c->sense_wire().z());
        }
        UFW_ASSERT(prev_max < min, "Stations {} and {} along z: wires up to z {} mm, then from {} mm", k - 1, k,
                   prev_max, min);
      }

      // Views of the station.
      const auto& views = tracker.views(stat);
      UFW_ASSERT(!views.empty(), "Station {} along z has no views", k);
      std::size_t n_view_wires = 0;
      for (std::size_t v = 0; v != views.size(); ++v) {
        const auto& view = views[v];
        UFW_ASSERT(view.angle >= -M_PI_2 && view.angle < M_PI_2, "View {} of station {}: angle {} rad", v, k,
                   view.angle);
        UFW_ASSERT(v == 0 || views[v - 1].angle + tol <= view.angle, "Views {} and {} of station {}: angles {} and {}",
                   v - 1, v, k, views[v - 1].angle, view.angle);
        UFW_ASSERT(!view.wires.empty(), "View {} of station {} has no wires", v, k);
        for (const auto* w : view.wires) {
          UFW_ASSERT(w->parent == &stat, "A wire of view {} of station {} is not of that station", v, k);
          UFW_ASSERT(std::abs(std::remainder(w->angle() - view.angle, M_PI)) < tol,
                     "A wire of view {} of station {} has angle {}, the view {}", v, k, w->angle(), view.angle);
          UFW_ASSERT(w->direction().Dot(view.wires.front()->direction()) > 0.,
                     "View {} of station {} has antiparallel wires", v, k);
          UFW_ASSERT(tracker.place(*w).view_index == v, "A wire of view {} of station {} has view index {}", v, k,
                     tracker.place(*w).view_index);
        }
        n_view_wires += view.wires.size();
      }
      UFW_ASSERT(views.size() == 1 || std::abs(std::remainder(views.back().angle - views.front().angle, M_PI)) >= tol,
                 "The first and last views of station {} have the same direction modulo pi", k);
      UFW_ASSERT(n_view_wires == stat.cells.size(), "Station {} along z: {} wires, {} in its views", k,
                 stat.cells.size(), n_view_wires);

      // Planes of the station.
      const auto& planes        = tracker.planes(stat);
      std::size_t n_plane_wires = 0;
      for (std::size_t p = 0; p != planes.size(); ++p) {
        const auto& plane = planes[p];
        UFW_ASSERT(p == 0 || plane.z - planes[p - 1].z > z_tol, "Planes {} and {} of station {}: z {} mm and {} mm",
                   p - 1, p, k, planes[p - 1].z, plane.z);
        UFW_ASSERT(!plane.wires.empty(), "Plane {} of station {} has no wires", p, k);
        for (const auto* w : plane.wires) {
          UFW_ASSERT(w->parent == &stat, "A wire of plane {} of station {} is not of that station", p, k);
          UFW_ASSERT(std::abs(w->head.z() - plane.z) <= z_tol && std::abs(w->tail.z() - plane.z) <= z_tol,
                     "A wire of plane {} of station {} goes from z {} mm to {} mm, the plane is at {} mm", p, k,
                     w->head.z(), w->tail.z(), plane.z);
          UFW_ASSERT(tracker.place(*w).plane_index == p, "A wire of plane {} of station {} has plane index {}", p, k,
                     tracker.place(*w).plane_index);
          UFW_ASSERT(tracker.place(*w).plane_along_z == next_plane,
                     "A wire of plane {} along z (plane {} of station {}) has plane_along_z {}", next_plane, p, k,
                     tracker.place(*w).plane_along_z);
          UFW_ASSERT(std::abs(std::remainder(w->angle() - plane.wires.front()->angle(), M_PI)) < tol,
                     "Plane {} of station {} has wires at {} rad and {} rad", p, k, plane.wires.front()->angle(),
                     w->angle());
        }
        n_plane_wires += plane.wires.size();
        // The position of the plane along z in the tracker: the planes of the stations along z, counted
        UFW_ASSERT(plane.station_index == k && plane.along_z == next_plane,
                   "Plane {} of station {} has station_index {} and along_z {}, expected {} and {}", p, k,
                   plane.station_index, plane.along_z, k, next_plane);
        UFW_ASSERT(tracker.get_plane_by_z_order(next_plane) == &plane,
                   "get_plane_by_z_order({}) is not plane {} of station {}", next_plane, p, k);
        UFW_ASSERT(next_plane == 0 || plane.z > tracker.get_plane_by_z_order(next_plane - 1)->z,
                   "Planes {} and {} along z: z {} mm and {} mm", next_plane - 1, next_plane,
                   tracker.get_plane_by_z_order(next_plane - 1)->z, plane.z);
        ++next_plane;
      }
      UFW_ASSERT(n_plane_wires == stat.cells.size(), "Station {} along z: {} wires, {} in its planes", k,
                 stat.cells.size(), n_plane_wires);

      // Places of the wires.
      for (const auto& c : stat.cells) {
        const auto& p = tracker.place(c->sense_wire());
        UFW_ASSERT(p.station_index == k, "A wire of station {} along z has station index {}", k, p.station_index);
        UFW_ASSERT(p.wire_index == next_wire, "Wire {} has identifier {}", next_wire, p.wire_index);
        ++next_wire;
      }
    }
    UFW_ASSERT(tracker.wire_count() == next_wire, "wire_count() {}, {} wires in the stations", tracker.wire_count(),
               next_wire);
    UFW_ASSERT(tracker.plane_count() == next_plane, "plane_count() {}, {} planes in the stations",
               tracker.plane_count(), next_plane);

    // The lookups reject a station and a wire of no tracker.
    const tracker_info::station foreign_station{};
    const tracker_info::wire foreign_wire{};
    const auto throws_out_of_range = [](const auto& f) {
      try {
        f();
      } catch (const std::out_of_range&) {
        return true;
      }
      return false;
    };
    UFW_ASSERT(throws_out_of_range([&] { tracker.get_station_by_z_order(stations.size()); }),
               "get_station_by_z_order() beyond the last station does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.get_plane_by_z_order(tracker.plane_count()); }),
               "get_plane_by_z_order() beyond the last plane does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.index_along_z(foreign_station); }),
               "index_along_z() of a foreign station does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.views(foreign_station); }),
               "views() of a foreign station does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.planes(foreign_station); }),
               "planes() of a foreign station does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.place(foreign_wire); }),
               "place() of a foreign wire does not throw std::out_of_range");
    UFW_ASSERT(throws_out_of_range([&] { tracker.get_station_by_ID(255); }),
               "get_station_by_ID(255), an ID of no station, does not throw std::out_of_range");

    std::size_t n_views = 0, n_planes = 0;
    for (const auto* s : along_z) {
      n_views += tracker.views(*s).size();
      n_planes += tracker.planes(*s).size();
    }
    UFW_INFO("[TRACKER STATIONS] {} stations along z from z = {} mm to {} mm, {} views, {} planes, {} wires",
             along_z.size(), along_z.empty() ? NAN : along_z.front()->z(), along_z.empty() ? NAN : along_z.back()->z(),
             n_views, n_planes, tracker.wire_count());

    if (!m_tracker_stations) {
      return;
    }
    const ufw::json& ref = *m_tracker_stations;

    // The station of each ID is the station of main before issue 203: exact z, target and number of wires.
    const auto& by_id = ref.at("stations_by_id");
    UFW_ASSERT(by_id.size() == stations.size(), "{} stations, expected {}", stations.size(), by_id.size());
    for (std::size_t i = 0; i != by_id.size(); ++i) {
      const tracker_info::station& stat = *tracker.get_station_by_ID(i);
      const double z                    = by_id[i].at(0).get<double>();
      const int target                  = by_id[i].at(1).get<int>();
      const std::size_t n_wires         = by_id[i].at(2).get<std::size_t>();
      UFW_ASSERT(stat.z() == z && stat.target == target && stat.cells.size() == n_wires,
                 "get_station_by_ID({}): z {} mm, target {}, {} wires; expected z {} mm, target {}, {} wires", i,
                 stat.z(), stat.target, stat.cells.size(), z, target, n_wires);
    }
    if (ref.contains("wires")) {
      UFW_ASSERT(tracker.wire_count() == ref.at("wires").get<std::size_t>(), "wire_count() {}, expected {}",
                 tracker.wire_count(), ref.at("wires").get<std::size_t>());
    }

    // The view angles of each station [deg in the configuration].
    const auto default_angles = ref.at("view_angles").get<std::vector<double>>();
    const auto angles_by_id   = ref.value("view_angles_by_id", ufw::json::object());
    for (std::size_t i = 0; i != stations.size(); ++i) {
      const auto id       = std::to_string(i);
      const auto expected = angles_by_id.contains(id) ? angles_by_id.at(id).get<std::vector<double>>() : default_angles;
      const auto& views   = tracker.views(*stations[i]);
      UFW_ASSERT(views.size() == expected.size(), "Station ID {} has {} views, expected {}", i, views.size(),
                 expected.size());
      for (std::size_t v = 0; v != views.size(); ++v) {
        UFW_ASSERT(std::abs(views[v].angle - expected[v] * M_PI / 180.0) < tol,
                   "View {} of station ID {} has angle {} rad, expected {} deg", v, i, views[v].angle, expected[v]);
      }
    }

    // The planes of each station: their z relative to the station and the DAQ plane number of their wires.
    const auto& planes_by_target = ref.at("planes_by_target");
    for (const auto* s : along_z) {
      const auto& expected  = planes_by_target.at(std::to_string(int(s->target)));
      const auto offsets    = expected.at("z").get<std::vector<double>>();
      const auto daq_planes = expected.at("daq_planes").get<std::vector<std::uint32_t>>();
      const auto& planes    = tracker.planes(*s);
      UFW_ASSERT(planes.size() == offsets.size() && planes.size() == daq_planes.size(),
                 "Station ID {} has {} planes, expected {}", s->supermodule, planes.size(), offsets.size());
      for (std::size_t p = 0; p != planes.size(); ++p) {
        UFW_ASSERT(std::abs(planes[p].z - (s->z() + offsets[p])) <= z_tol,
                   "Plane {} of station ID {} is at z {} mm, expected {} mm", p, s->supermodule, planes[p].z,
                   s->z() + offsets[p]);
        for (const auto* w : planes[p].wires) {
          UFW_ASSERT(w->daq_channel.channel >> 16 == daq_planes[p],
                     "Plane {} of station ID {} has a wire of DAQ plane {}, expected {}", p, s->supermodule,
                     w->daq_channel.channel >> 16, daq_planes[p]);
        }
      }
    }

    // The place of known wires: [link, channel, station index along z, view index, plane index, identifier].
    for (const auto& entry : ref.at("wire_places")) {
      const auto e = entry.get<std::vector<std::size_t>>();
      UFW_ASSERT(e.size() == 6, "A wire_places entry has {} numbers, expected 6", e.size());
      sand::channel_id ch = stations.at(e[0])->cells.front()->sense_wire().daq_channel;
      ch.channel          = static_cast<sand::channel_id::channel_t>(e[1]);
      const auto& p       = tracker.place(tracker.wire_at(ch));
      UFW_ASSERT(p.station_index == e[2] && p.view_index == e[3] && p.plane_index == e[4] && p.wire_index == e[5],
                 "Wire {}/{:#x} is at ({}, {}, {}, {}), expected ({}, {}, {}, {})", e[0], e[1], p.station_index,
                 p.view_index, p.plane_index, p.wire_index, e[2], e[3], e[4], e[5]);
    }
    UFW_INFO("[TRACKER STATIONS] {} stations by ID, the views, the planes and {} wire places as expected", by_id.size(),
             ref.at("wire_places").size());
  }

  /**
   * @brief Checks the material layers of the tracker stations: geometry only.
   *
   * For every layer: positive thickness, ordering by z without overlaps, no wire material on the sampling line, a
   * material name that is in root_tgeomanager::materials() (the key sand::material_table::at() is asked with), X0
   * equal to TGeoMaterial::GetRadLen() of that material and x/X0 equal to thickness / X0. For the target stations:
   * the target layer, its thickness against the target box, rho X0 of the target material and the target density
   * against the density of the TGeoMaterial converted from Geant4 units with CLHEP.
   */
  void geoinfo::test_tracker_materials(const sand::geoinfo::tracker_info& tracker) {
    using tracker_info   = sand::geoinfo::tracker_info;
    constexpr double tol = 1e-6; // mm
    // rho * X0 [g/cm2], independent of the density in the geometry: Geant4 10.6.3 G4_GRAPHITE (193.2 mm at
    // 2.21 g/cm3) and G4_POLYPROPYLENE (497.5 mm at 0.900 g/cm3).
    const std::map<std::string, double> x0_g_cm2 = {{"Graphite", 42.70}, {"C3H6", 44.77}};
    // Wire materials: the sampling line must not cross a wire head-on (in the STT it passes between wires).
    const std::array<std::string, 2> wire_materials = {"Gold", "Tungsten"};
    // The materials of the geometry by name: every layer must name one of them, so that sand::material_table::at()
    // finds it.
    std::map<std::string, const TGeoMaterial*> geometry_materials;
    for (const TGeoMaterial* m : instance<sand::root_tgeomanager>().materials()) {
      geometry_materials.emplace(m->GetName(), m);
    }
    bool printed[3]      = {false, false, false};
    std::size_t n_layers = 0;
    std::map<std::string, std::size_t> layer_materials;
    for (const auto& sptr : tracker.stations()) {
      const tracker_info::station& stat = *sptr;
      const auto& layers                = stat.layers;
      UFW_ASSERT(!layers.empty(), "Station at z = {} mm has no material layers", stat.top_north.z());
      n_layers += layers.size();
      for (std::size_t i = 0; i != layers.size(); ++i) {
        const auto& l = layers[i];
        UFW_ASSERT(l.z_max > l.z_min, "Layer {} ({}) has thickness {} mm", i, l.material, l.thickness());
        UFW_ASSERT(i == 0 || l.z_min >= layers[i - 1].z_max - tol, "Layers {} and {} overlap in z", i - 1, i);
        UFW_ASSERT(std::find(wire_materials.begin(), wire_materials.end(), l.material) == wire_materials.end(),
                   "Layer {} at z [{}, {}] mm is made of wire material {}", i, l.z_min, l.z_max, l.material);
        auto gm = geometry_materials.find(l.material);
        UFW_ASSERT(gm != geometry_materials.end(), "Layer {} at z [{}, {}] mm: material '{}' is not in the geometry", i,
                   l.z_min, l.z_max, l.material);
        UFW_ASSERT(l.radiation_length > 0 && l.radiation_length == gm->second->GetRadLen(),
                   "Layer {} ({}) has X0 {} mm, the geometry {} mm", i, l.material, l.radiation_length,
                   gm->second->GetRadLen());
        UFW_ASSERT(l.x_over_x0() == l.thickness() / l.radiation_length, "Layer {} ({}) has x/X0 {}", i, l.material,
                   l.x_over_x0());
        ++layer_materials[l.material];
      }
      static const char* station_names[] = {"tracking", "C3H6", "graphite"};
      UFW_INFO("[TRACKER MATERIAL] station z [{:.2f}, {:.2f}] mm {:<8} {:3} layers, radiation_lengths() = {:.5f}",
               layers.front().z_min, layers.back().z_max, station_names[stat.target < 3 ? stat.target : 0],
               layers.size(), stat.radiation_lengths());
      if (stat.target == tracker_info::TRKONLY) {
        continue;
      }
      // The target is the thickest layer of the target material.
      const std::string target_name              = stat.target == tracker_info::CARBON ? "Graphite" : "C3H6";
      const tracker_info::material_layer* target = nullptr;
      for (const auto& l : layers) {
        if (l.material == target_name && (!target || l.thickness() > target->thickness())) {
          target = &l;
        }
      }
      UFW_ASSERT(target, "Station at z = {} mm has no {} layer", stat.top_north.z(), target_name);
      UFW_ASSERT(std::abs(target->thickness() - stat.target_box.z()) < tol,
                 "{} layer is {} mm thick, the target box {} mm", target_name, target->thickness(),
                 stat.target_box.z());
      // Same conversion as tracker_info, computed here independently from the TGeoMaterial: bit for bit.
      const double geometry_density = geometry_materials.at(target_name)->GetDensity() / (CLHEP::g / CLHEP::cm3);
      UFW_ASSERT(stat.target_density == geometry_density, "Target density {} g/cm3, the geometry {} g/cm3",
                 stat.target_density, geometry_density);
      const double rho_x0 = stat.target_density * target->radiation_length / 10.0; // g/cm2
      UFW_ASSERT(std::abs(rho_x0 / x0_g_cm2.at(target_name) - 1.0) < 0.01, "{} has rho X0 = {} g/cm2", target_name,
                 rho_x0);
      const auto& expected_thickness = stat.target == tracker_info::CARBON ? m_carbon_thickness : m_c3h6_thickness;
      if (expected_thickness) {
        UFW_ASSERT(std::abs(target->thickness() - *expected_thickness) < tol, "{} target is {} mm thick, expected {}",
                   target_name, target->thickness(), *expected_thickness);
      }
      const double budget = stat.radiation_lengths();
      if (stat.target == tracker_info::CARBON) {
        if (m_carbon_budget) {
          UFW_ASSERT(budget > (*m_carbon_budget)[0] && budget < (*m_carbon_budget)[1],
                     "Graphite station budget {} X0 outside [{}, {}]", budget, (*m_carbon_budget)[0],
                     (*m_carbon_budget)[1]);
        }
        if (m_non_target_budget) {
          const double rest = budget - target->x_over_x0();
          UFW_ASSERT(rest > (*m_non_target_budget)[0] && rest < (*m_non_target_budget)[1],
                     "Graphite station budget without target {} X0 outside [{}, {}]", rest, (*m_non_target_budget)[0],
                     (*m_non_target_budget)[1]);
        }
      }
      if (!printed[stat.target]) {
        printed[stat.target] = true;
        UFW_INFO("[TRACKER MATERIAL] {} station, {} layers, {} X0 in total, target density {:.6g} g/cm3:", target_name,
                 layers.size(), budget, stat.target_density);
        for (const auto& l : layers) {
          UFW_INFO("[TRACKER MATERIAL]   z [{:.4f}, {:.4f}] mm {:9.4f} mm {:<16} X0 {:.1f} mm x/X0 {:.3e}", l.z_min,
                   l.z_max, l.thickness(), l.material, l.radiation_length, l.x_over_x0());
        }
      }
    }
    for (const auto& [name, n] : layer_materials) {
      UFW_INFO("[TRACKER MATERIAL] material {:<16} {:6} layers, in the geometry", name, n);
    }
    UFW_INFO("[TRACKER MATERIAL] {} stations, {} layers checked, {} materials, all in the {} materials of the geometry",
             tracker.stations().size(), n_layers, layer_materials.size(), geometry_materials.size());
  }

}; // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::geoinfo)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::geoinfo)
