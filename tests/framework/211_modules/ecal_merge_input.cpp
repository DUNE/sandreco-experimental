#include <utility>
#include <vector>

#include <clustering_utilities/clustering_utilities.hpp>
#include <ecal/hit.h>

#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::test {

  namespace {

    ecal::reco_cell make_cell(pos_3d position, double time, double energy, unsigned int tag) {
      channel_id begin_channel{};
      begin_channel.raw         = 0;
      begin_channel.subdetector = subdetector_t::ECAL;
      begin_channel.channel     = 2 * tag;
      auto end_channel          = begin_channel;
      end_channel.channel       = 2 * tag + 1;

      ecal::reco_cell cell;
      cell.begin         = ecal::digit(begin_channel, time + 20.0, tag + 10.0, 2.0);
      cell.end           = ecal::digit(end_channel, time + 30.0, tag + 20.0, 3.0);
      cell.begin_present = cell.end_present = true;
      cell.n_complete_candidates_in_cell    = 1;
      cell.position                         = position;
      cell.time                             = reco::timerange(time);
      cell.e                                = energy;
      return cell;
    }

    ecal::hit make_hit(std::vector<ecal::reco_cell> cells) {
      ecal::hit hit;
      hit.cells        = std::move(cells);
      hit.digit_window = reco::timerange(150.0, 100.0, 200.0);
      hit.type         = ecal::hit::topology::barrel;
      ecal::clustering_utilities::calculate_quantities(hit);
      static_cast<reco::hit&>(hit) = reco::hit(hit.centre(), dir_3d(1.0, 0.0, 0.0), hit.t(), 4.0);
      hit.apex                     = pos_3d(1.0, 2.0, 3.0);
      hit.fit                      = ecal::hit::fit_status::success;
      return hit;
    }

  } // namespace

  class ecal_merge_input : public ufw::process {
   public:
    ecal_merge_input() : process({}, {{"hits", "sand::ecal::ecal_hits"}}) {}

    void run() override {
      auto a = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 0.0, 1.0, 1)});
      auto b = make_hit({make_cell(pos_3d(200.0, 0.0, 0.0), 0.0, 1.0, 2)});
      auto c = make_hit({make_cell(pos_3d(300.0, 0.0, 0.0), 0.0, 1.0, 3)});
      std::vector<ecal::hit> clusters;
      switch (ufw::context::current()->id()) {
      case 0:
        break;
      case 1:
        clusters = {a};
        break;
      case 2:
        clusters = {a, b, c};
        break;
      case 3:
        clusters = {b, a, c};
        break;
      case 4:
        clusters = {a, c, b};
        break;
      case 5:
        b        = make_hit({make_cell(pos_3d(250.0, 0.0, 0.0), 0.0, 1.0, 2)});
        clusters = {a, b};
        break;
      case 6:
        b        = make_hit({make_cell(pos_3d(249.999, 0.0, 0.0), 0.0, 1.0, 2)});
        clusters = {a, b};
        break;
      case 7:
        b        = make_hit({make_cell(pos_3d(250.001, 0.0, 0.0), 0.0, 1.0, 2)});
        clusters = {a, b};
        break;
      case 8:
        b        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 2.5, 1.0, 2)});
        clusters = {a, b};
        break;
      case 9:
        b        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 2.499, 1.0, 2)});
        clusters = {a, b};
        break;
      case 10:
        b        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 2.501, 1.0, 2)});
        clusters = {a, b};
        break;
      case 11:
        b        = make_hit({make_cell(pos_3d(180.0, 180.0, 0.0), 0.0, 1.0, 2)});
        clusters = {a, b};
        break;
      case 12:
        b.digit_window = reco::timerange(150.0, 101.0, 200.0);
        clusters       = {a, b};
        break;
      case 13:
        b.digit_window = reco::timerange(151.0, 100.0, 200.0);
        clusters       = {a, b};
        break;
      case 14:
        b.digit_window = reco::timerange(150.0, 100.0, 201.0);
        clusters       = {a, b};
        break;
      case 15:
        b.type   = ecal::hit::topology::endcap;
        clusters = {a, b};
        break;
      case 16:
        a = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 0.0, 1.0, 1), make_cell(pos_3d(10.0, 20.0, 0.0), 1.0, 3.0, 2)});
        b = make_hit({make_cell(pos_3d(50.0, 30.0, 20.0), 1.0, 2.0, 3)});
        b.cells[0].begin = ecal::digit(a.cells[0].begin.channel(), 21.0, 13.0, 5.0);
        b.cells[0].end   = ecal::digit(a.cells[0].end.channel(), 31.0, 23.0, 6.0);
        clusters         = {a, b};
        break;
      case 17:
        a.cells[0].time = reco::timerange(0.0, 100.0);
        b               = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 10.0, 1.0, 2)});
        b.cells[0].time = reco::timerange(10.0, 100.0);
        a               = make_hit(a.cells);
        b               = make_hit(b.cells);
        clusters        = {a, b};
        break;
      case 18:
        a.type   = ecal::hit::topology::unknown;
        clusters = {a, b};
        break;
      case 19: {
        // A and B must merge across an intervening cluster from a different time slice.
        auto d         = make_hit({make_cell(pos_3d(100.0, 0.0, 0.0), 0.0, 1.0, 4)});
        d.digit_window = reco::timerange(50.0, 0.0, 100.0);
        a.type         = ecal::hit::topology::mixed;
        b.type         = ecal::hit::topology::endcap;
        clusters       = {a, d, b, c};
        break;
      }
      case 20:
        b        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 2.0, 1.0, 2)});
        c        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 3.0, 1.0, 3)});
        clusters = {a, b, c};
        break;
      case 21:
        // The validation script selects this pair for the 350 mm distance limit.
        clusters = {a, c};
        break;
      case 22:
        // The validation script selects this pair for the 4 ns time limit.
        b        = make_hit({make_cell(pos_3d(0.0, 0.0, 0.0), 3.0, 1.0, 2)});
        clusters = {a, b};
        break;
      default:
        UFW_ASSERT(false, "Unknown merge test context");
      }

      auto& output = set<ecal::ecal_hits>("hits");
      output.clear();
      for (auto& hit : clusters) {
        output.push_back(std::move(hit));
      }
    }
  };

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::ecal_merge_input)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::ecal_merge_input)
