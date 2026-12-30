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

  /// Every quantity of a state
  inline std::string dump(const sand::tracker::state& state) {
    std::string s = "z" + bits(state.z) + ';' + std::to_string(sign(state.motion));
    for (unsigned int i = 0; i < sand::tracker::state::s_dim; ++i) {
      s += ';' + bits(state.par[i]);
      for (unsigned int j = 0; j <= i; ++j) {
        s += ';' + bits(state.cov(i, j));
      }
    }
    return s;
  }

  /// Every quantity of a track, the keys of its hits and its fits included
  inline std::string dump(const sand::tracker::track& t) {
    std::string s = std::to_string(t.slice) + ";n" + std::to_string(t.hits.size());
    for (auto const& hit : t.hits) {
      s += ";h" + std::to_string(hit.hit.get()) + ';' + std::to_string(sign(hit.side)) + ';' + bits(hit.weight);
    }
    s += ";F" + std::to_string(t.fits.size());
    for (auto const& fit : t.fits) {
      s += ';' + std::to_string(fit.particle) + ';' + bits(fit.chi2) + ';' + bits(fit.ndf) + ";s"
         + std::to_string(fit.states.size());
      for (auto const& state : fit.states) {
        s += ';' + dump(state);
      }
    }
    // The failures last: they are free text (without ',' or newlines in these tests)
    for (auto const& fit : t.fits) {
      s += ";failure=" + fit.failure;
    }
    return s;
  }

} // namespace sand::test::tracker_dump
