#pragma once

#include <vector>

#include <common/hit.h>
#include <tracker/digi.h>

namespace sand::tracker {

  /// @brief Tracker cluster: a group of digis on adjacent wires produced by the clustering.
  ///
  /// Inherits reco::hit for the centroid, primary axis, time and width. The clustering
  /// leaves them NaN for now; they are to be filled by a cluster fit.
  struct cluster : public reco::hit {
    cluster()
      : reco::hit(pos_3d(NAN, NAN, NAN), dir_3d(NAN, NAN, NAN), reco::timerange(), NAN) {}

    /// Owned member digis.
    std::vector<digi> digis;

    /// Total charge, sum of the member ADCs.
    double e = NAN;
  };
} // namespace sand::tracker

SAND_DATA_COLLECTION(sand::tracker, cluster, clusters)
