#include <cstdint>

#include <ecal/reco_cell.h>
#include <geoinfo/ecal_info.hpp>
#include <geoinfo/geoinfo.hpp>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    using cell_id = sand::geoinfo::ecal_info::cell_id;

    cell_id id(geo_id::region_t region, std::uint8_t module, std::uint8_t row, std::uint8_t column) {
      cell_id result;
      result.region        = region;
      result.module_number = module;
      result.row           = row;
      result.column        = column;
      return result;
    }

  } // namespace

  class ecal_preclustering_input : public ufw::process {
   public:
    ecal_preclustering_input()
      : process({}, {{"reco_cells", "sand::ecal::reco_cells"}, {"timeranges", "sand::reco::timeranges"}}) {}

    void run() override {
      const auto& geometry = instance<sand::geoinfo>().ecal();
      auto& cells          = set<ecal::reco_cells>("reco_cells");
      auto& windows        = set<reco::timeranges>("timeranges");

      auto make_cell = [&](cell_id cid, double tdc, double energy = 1.0) {
        using face           = sand::geoinfo::ecal_info::face_location;
        const auto& physical = geometry.at(cid);
        ecal::reco_cell cell;
        cell.begin         = ecal::digit(geometry.channel({cid, face::begin}), tdc, 10.0, 0.0);
        cell.end           = ecal::digit(geometry.channel({cid, face::end}), tdc, 10.0, 0.0);
        cell.begin_present = cell.end_present = true;
        cell.n_complete_candidates_in_cell    = 1;
        cell.position                         = physical.offset2position(0.0);
        cell.time = reco::timerange(tdc - physical.total_pathlength() / (2.0 * physical.get_fiber().light_velocity));
        cell.e    = energy;
        return cell;
      };

      const auto a = id(geo_id::BARREL, 0, 0, 0);
      const auto b = id(geo_id::BARREL, 0, 0, 1);
      const auto c = id(geo_id::BARREL, 0, 0, 2);
      const reco::timerange full(150.0, 100.0, 200.0);

      cells.clear();
      windows.assign({full});
      switch (ufw::context::current()->id()) {
      case 0: {
        // Weighted pair, then a transitive A-B-C chain with two entries for A.
        auto left      = make_cell(a, 120.0, 2.0);
        auto right     = make_cell(b, 130.0, 6.0);
        left.position  = pos_3d(10.0, 20.0, 30.0);
        right.position = pos_3d(30.0, 40.0, 50.0);
        left.time      = reco::timerange(20.0);
        right.time     = reco::timerange(40.0);
        windows.emplace_back(250.0, 200.0, 300.0);
        cells.assign({right, left, make_cell(c, 230.0), make_cell(a, 210.0), make_cell(b, 220.0), make_cell(a, 240.0)});
        break;
      }
      case 1: {
        // None of the excluded B entries may connect A and C in the first window.
        windows.assign({reco::timerange(50.0, 0.0, 100.0), full, reco::timerange(350.0, 300.0, 400.0)});
        auto early                                  = make_cell(a, 0.0);
        auto late                                   = make_cell(b, 100.0);
        early.time                                  = reco::timerange(120.0);
        late.time                                   = reco::timerange(80.0);
        auto ambiguous                              = make_cell(b, 20.0);
        ambiguous.cell_has_competing_complete_pairs = true;
        auto incomplete                             = make_cell(b, 30.0);
        incomplete.end_present                      = false;
        auto recovered                              = make_cell(b, 40.0);
        recovered.originally_incomplete             = true;
        cells.assign({late, early, make_cell(c, 50.0), make_cell(b, 10.0, 0.0), ambiguous, incomplete, recovered,
                      make_cell(a, 250.0), make_cell(c, 400.0)});
        break;
      }
      case 2:
        // Barrel wraparound and an endcap module boundary in the same window.
        cells.assign({make_cell(id(geo_id::BARREL, 23, 0, 11), 120.0), make_cell(a, 120.0),
                      make_cell(id(geo_id::ENDCAP_A, 1, 0, 5), 120.0), make_cell(id(geo_id::ENDCAP_A, 2, 0, 2), 120.0),
                      make_cell(id(geo_id::ENDCAP_B, 2, 0, 0), 120.0)});
        break;
      default:
        UFW_ASSERT(false, "Unknown preclustering test context");
      }
    }
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_preclustering_input)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_preclustering_input)
