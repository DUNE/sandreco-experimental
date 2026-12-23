#include "time_windows.hpp"

#include <common/timeslicer.h>

#include <ufw/utils.hpp>

#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace sand::tracker {

  namespace {

    // A time-ordered reference to a hit of the store `tracker_hits`, for sand::reco::timeslicer: the key of the hit and
    // the time t() the windows are made of, the start (earliest) of the interval of the crossing times of the hit,
    // sand::tracker::wire_hit::crossing_interval().earliest(). It does not resolve the key; the hit is *key() in the
    // context of the store.
    class timed_hit {
     public:
      timed_hit(tracker_hits_index key, double time) : m_key(key), m_time(time) {}

      // Start of the crossing interval of the hit [ns]: the time of the windows, used by sand::reco::timeslicer
      double t() const { return m_time; }

      // Key of the hit in the store `tracker_hits`
      const tracker_hits_index& key() const { return m_key; }

      // Position of the hit in the store
      std::size_t position() const { return m_key.get(); }

     private:
      tracker_hits_index m_key; // Key of the hit
      double m_time;            // Start of the crossing interval [ns]
    };

    static_assert(sand::reco::is_time_ordered<timed_hit>, "sand::reco::timeslicer needs t() on the references");

    // The hits of a store as time-ordered references: by t() (the start of the crossing interval), equal times by
    // position in the store, so that the order is reproducible. The crossing interval of every hit is finite: not
    // checked here, the hit builder checks it as it makes each hit.
    std::vector<timed_hit> time_ordered_hits(const tracker_hits& hits) {
      std::vector<timed_hit> refs;
      refs.reserve(hits.size());
      for (std::size_t i = 0; i < hits.size(); ++i) {
        refs.emplace_back(hits.key(i), hits[i].crossing_interval().earliest());
      }
      std::sort(refs.begin(), refs.end(), [](const timed_hit& lhs, const timed_hit& rhs) {
        return lhs.t() < rhs.t() || (lhs.t() == rhs.t() && lhs.position() < rhs.position());
      });
      return refs;
    }

  } // namespace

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

} // namespace sand::tracker
