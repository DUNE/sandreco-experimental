#include "time_windows.hpp"
#include "timed_hit.hpp"

#include <common/timeslicer.h>

#include <ufw/utils.hpp>

#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace sand::tracker {

  std::vector<reco::timerange> make_time_windows(const tracker_hits& hits, double margin, std::size_t min_hits) {
    std::vector<reco::timerange> windows;
    auto const refs = time_ordered_hits(hits);
    std::vector<double> bests;

    // Close the window of the hits in bests, from earliest to the end `end`
    auto const close = [&](double earliest, double end) {
      if (bests.size() >= min_hits) {
        // Both central values are in [earliest, end]: so is their midpoint 0.5 * (a + b), the rounding being monotonic
        double const best = TMath::Median(static_cast<Long64_t>(bests.size()), bests.data());
        windows.emplace_back(best, earliest, std::nextafter(end, std::numeric_limits<double>::infinity()));
      }
      bests.clear();
    };

    double earliest = 0.;
    double end      = 0.;
    for (auto const& r : refs) {
      auto const t = hits[r.position()].crossing_interval();
      // The gap start - end, not start against end + margin: the sum would round a gap just above the margin to it
      if (!bests.empty() && t.earliest() - end > margin) {
        close(earliest, end);
      }
      if (bests.empty()) {
        earliest = t.earliest();
        end      = t.latest();
      }
      end = std::max(end, t.latest());
      bests.push_back(t.best());
    }
    if (!bests.empty()) {
      close(earliest, end);
    }
    return windows;
  }

  std::vector<std::vector<tracker_hits_index>> hits_per_window(const tracker_hits& hits,
                                                               const reco::timeranges& windows) {
    for (std::size_t i = 0; i < windows.size(); ++i) {
      auto const& w = windows[i];
      if (std::isnan(w.earliest()) || std::isnan(w.latest()) || std::isnan(w.best()) || !(w.earliest() < w.latest())
          || w.earliest() > w.best() || w.best() > w.latest() || (i != 0 && windows[i - 1].latest() > w.earliest())) {
        UFW_ERROR("sand::tracker::hits_per_window: the time windows must be ordered, disjoint, nonempty intervals "
                  "with earliest <= best <= latest; window {} is {}.",
                  i, w);
      }
    }
    std::vector<std::vector<tracker_hits_index>> result(windows.size());
    if (windows.empty()) {
      return result;
    }
    auto const refs = time_ordered_hits(hits);
    reco::timeslicer const slicer(std::vector<reco::timerange>(windows.begin(), windows.end()));
    // slice_disjoint() leaves out the windows without hits: match each slice with its window by its bounds, the
    // windows being disjoint
    std::size_t w = 0;
    for (auto const& slice : slicer.slice_disjoint(refs.begin(), refs.end())) {
      while (windows[w].earliest() != slice.earliest() || windows[w].latest() != slice.latest()) {
        ++w;
      }
      auto& keys = result[w];
      keys.reserve(slice.size());
      for (auto const& r : slice) {
        keys.push_back(r.key());
      }
      ++w;
    }
    return result;
  }

  bool in_half_open_interval(double t, double earliest, double latest, double tolerance) {
    return t >= earliest - tolerance && t < latest + tolerance;
  }

  bool in_closed_interval(double t, double earliest, double latest, double tolerance) {
    return t >= earliest - tolerance && t <= latest + tolerance;
  }

} // namespace sand::tracker
