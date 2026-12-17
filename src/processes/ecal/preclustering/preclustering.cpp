#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include <common/timeslicer.h>
#include <ecal/clustering_utilities.hpp>
#include <ecal/hit.h>
#include <geoinfo/ecal_info.hpp>
#include <geoinfo/geoinfo.hpp>

#include <ufw/factory.hpp>

#include "preclustering.hpp"

namespace sand::ecal {

  namespace {

    using cell_id = geoinfo::ecal_info::cell_id;

    // Non-owning reco_cell entry with a cached physical cell ID for sorting and traversal.
    struct cell_ref {
      const reco_cell* cell;
      cell_id id;

      // Use the begin-digit TDC for membership; fibre-corrected cell.time may lie outside the digit window.
      double t() const { return cell->begin.tdc(); }
    };

    cell_id validate_cell(const reco_cell& cell, const geoinfo::ecal_info& ecal) {
      using face       = geoinfo::ecal_info::face_location;
      const auto begin = ecal.pmt(cell.begin.channel());
      const auto end   = ecal.pmt(cell.end.channel());
      // Require begin/end readout faces of the same known ECAL cell.
      if (cell.begin.channel().subdetector != subdetector_t::ECAL
          || cell.end.channel().subdetector != subdetector_t::ECAL || begin.face_ != face::begin
          || end.face_ != face::end || begin.cell_.raw != end.cell_.raw || !ecal.contains(begin.cell_)) {
        UFW_ERROR("ECAL preclustering: invalid complete digit pair for cell {}", begin.cell_.raw);
      }
      const auto& time = cell.time;
      // Reject nonfinite observables before time sorting and weighted accumulation.
      if (!std::isfinite(cell.e) || cell.e < 0.0 || !std::isfinite(cell.position.x())
          || !std::isfinite(cell.position.y()) || !std::isfinite(cell.position.z()) || !std::isfinite(time.best())
          || !std::isfinite(time.earliest()) || !std::isfinite(time.latest()) || time.earliest() > time.best()
          || time.best() > time.latest() || !std::isfinite(cell.begin.tdc()) || !std::isfinite(cell.end.tdc())) {
        UFW_ERROR("ECAL preclustering: invalid reconstructed quantities for cell {}", begin.cell_.raw);
      }
      return begin.cell_;
    }
  } // namespace

  preclustering::preclustering()
    : process({{"reco_cells", "sand::ecal::reco_cells"}, {"timeranges", "sand::reco::timeranges"}},
              {{"hits", "sand::ecal::ecal_hits"}}) {}

  void preclustering::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_print_output = cfg.value("print_output", m_print_output);
  }

  void preclustering::run() {
    const auto& ecal    = instance<geoinfo>().ecal();
    const auto& input   = get<reco_cells>("reco_cells");
    const auto& windows = get<reco::timeranges>("timeranges");
    auto& output        = set<ecal_hits>("hits");
    UFW_ASSERT(&output == &ecal_hits_store(),
               "The product 'hits' of ECAL preclustering must have the public id ecal_hits_store, "
               "so that ECAL hit keys resolve against it.");
    output.clear();

    reco::timeslicer::validate_disjoint_windows(windows);
    // Select complete, unambiguous reco_cells with E > 0; exclude originally incomplete pairs.
    std::vector<cell_ref> ordered;
    ordered.reserve(input.size());
    for (const auto& cell : input) {
      if (!cell.unambiguous_complete() || cell.originally_incomplete || cell.e == 0.0) {
        continue;
      }
      ordered.push_back({&cell, validate_cell(cell, ecal)});
    }
    std::stable_sort(ordered.begin(), ordered.end(),
                     [](const auto& lhs, const auto& rhs) { return lhs.t() < rhs.t(); });
    const reco::timeslicer slicer(windows);
    // Scan disjoint windows once; omit windows without selected cells and cells in gaps.
    const auto views = slicer.slice_disjoint(ordered.cbegin(), ordered.cend());

    // Cluster each digit window independently.
    for (const auto& view : views) {
      // Group all accepted reco_cell references by raw physical cell ID.
      // Ascending raw IDs fix precluster seed order without cell_id comparisons.
      std::map<std::uint32_t, std::vector<cell_ref>> unassigned_cells;
      for (const auto& reco_cell_reference : view) {
        // begin.tdc() determined view membership; require end.tdc() in the same window.
        if (reco_cell_reference.cell->end.tdc() < view.earliest()
            || reco_cell_reference.cell->end.tdc() >= view.latest()) {
          UFW_ERROR("ECAL preclustering: both digits of cell {} must belong to the same digit window",
                    reco_cell_reference.id.raw);
        }
        unassigned_cells[reco_cell_reference.id.raw].push_back(reco_cell_reference);
      }
      UFW_DEBUG("ECAL preclustering: digit window [{}, {}) ns has {} eligible reconstructed cells in {} physical cells",
                view.earliest(), view.latest(), view.size(), unassigned_cells.size());

      // Build preclusters by breadth-first traversal of ecal.neighbours(), restricted
      // to physical cell IDs with accepted reco_cells. No additional position or
      // pairwise time cuts are applied.
      while (!unassigned_cells.empty()) {
        const auto seed                          = unassigned_cells.begin()->second.front().id;
        std::vector<cell_id> cell_ids_to_explore = {seed};
        std::vector<reco_cell> members;

        // Copy all reco_cells for this ID, then erase it to mark the ID assigned.
        // Erasing on discovery prevents duplicate assignments and revisits through cycles.
        auto append = [&](auto entry) {
          for (const auto& reco_cell_reference : entry->second) {
            members.push_back(*reco_cell_reference.cell);
          }
          unassigned_cells.erase(entry);
        };
        // Assign the seed before expanding its neighbours, including isolated seeds.
        append(unassigned_cells.begin());
        // The queue grows during traversal; keep the loop bound tied to its current size.
        for (std::size_t i = 0; i < cell_ids_to_explore.size(); ++i) {
          for (const auto neighbour : ecal.neighbours(cell_ids_to_explore[i])) {
            // Enforce region separation: barrel, endcap A and endcap B.
            if (neighbour.region != seed.region) {
              continue;
            }
            // Only neighbours with unassigned reco_cells can extend the precluster.
            const auto found = unassigned_cells.find(neighbour.raw);
            if (found != unassigned_cells.end()) {
              cell_ids_to_explore.push_back(neighbour);
              append(found);
            }
          }
        }
        // Build the precluster from its cells and calculate its properties.
        hit cluster;
        cluster.cells        = std::move(members);
        cluster.type         = seed.region == geo_id::BARREL ? hit::topology::barrel : hit::topology::endcap;
        cluster.digit_window = view;
        clustering_utilities::calculate_quantities(cluster);
        output.push_back(std::move(cluster));
      }
    }

    UFW_DEBUG("ECAL preclustering: {} reconstructed cells, {} digit windows, {} clusters", input.size(), windows.size(),
              output.size());
    if (m_print_output) {
      for (std::size_t i = 0; i < output.size(); ++i) {
        const auto& cluster = output[i];
        UFW_INFO("  precluster {}: digit window=[{}, {}) ns, {} cells, E={} MeV, centre={} mm, time={} ns, "
                 "time span={} ns, sigma=({}, {}, {}) mm",
                 i, cluster.digit_window.earliest(), cluster.digit_window.latest(), cluster.cells.size(), cluster.e,
                 cluster.centre(), cluster.t(), cluster.time_span, cluster.sigma[0], cluster.sigma[1],
                 cluster.sigma[2]);
        for (const auto& cell : cluster.cells) {
          UFW_INFO("    cell {}", ecal.pmt(cell.begin.channel()).cell_.raw);
        }
      }
    }
  }

} // namespace sand::ecal

UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::ecal::preclustering)
