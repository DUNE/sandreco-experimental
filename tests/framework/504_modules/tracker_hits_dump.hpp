#pragma once

// Text form of the tracker hits and tracks, shared by the framework tests 504_tracker_hits_write and
// 505_tracker_hits_read: the write run records it in a csv file, the read run compares the read-back objects with it.
// Doubles are written as their bit patterns, so the comparison is bit for bit; fields are separated by ';' and the
// csv by ','.

#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include <cstdint>
#include <cstring>
#include <string>

namespace sand::test::tracker_dump {

  /// Bit pattern of a double
  inline std::string bits(double v) {
    std::uint64_t b = 0;
    std::memcpy(&b, &v, sizeof(b));
    return std::to_string(b);
  }

  /// Every quantity of a hit: digit, channel, TDC and crossing interval (earliest, best, latest)
  inline std::string dump(const sand::tracker::wire_hit& h) {
    auto const& t = h.crossing_interval();
    std::string s = std::to_string(h.digit()) + ';' + std::to_string(h.channel().raw);
    for (double v : {h.tdc(), t.earliest(), t.best(), t.latest()}) {
      s += ';' + bits(v);
    }
    return s;
  }

  /// Every quantity of a track, the keys of its hits and the hypothesis summaries included
  inline std::string dump(const sand::tracker::track& t) {
    std::string s = std::to_string(t.fit_hypothesis) + ';' + std::to_string(static_cast<int>(t.direction)) + ';'
                  + std::to_string(t.z_direction) + ';' + std::to_string(static_cast<int>(t.status)) + ';'
                  + bits(t.chi2) + ';' + bits(t.ndf) + ';' + std::to_string(t.sites.size());
    for (auto const& site : t.sites) {
      s += ";z" + bits(site.z);
      for (double v : site.state) {
        s += ';' + bits(v);
      }
      for (double v : site.covariance) {
        s += ';' + bits(v);
      }
      s += ";n" + std::to_string(site.hits.size());
      for (auto const& h : site.hits) {
        s += ";h" + std::to_string(h.hit.get()) + ';' + std::to_string(static_cast<int>(h.side)) + ';'
           + bits(h.drift_radius) + ';' + bits(h.weight) + ';' + bits(h.residual) + ';' + bits(h.pull);
      }
    }
    s += ";H" + std::to_string(t.hypotheses.size());
    for (auto const& h : t.hypotheses) {
      s += ';' + std::to_string(h.hypothesis) + ';' + std::to_string(static_cast<int>(h.status)) + ';' + bits(h.chi2)
         + ';' + bits(h.ndf) + ';' + bits(h.qop) + ';' + bits(h.qop_sigma);
    }
    // The reasons of the status last: they are free text (without ',' or newlines in these tests)
    s += ";status_reason=" + t.status_reason;
    for (auto const& h : t.hypotheses) {
      s += ";hstatus_reason=" + h.status_reason;
    }
    return s;
  }

} // namespace sand::test::tracker_dump
