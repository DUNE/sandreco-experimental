#pragma once

#include <common/sand.h>
#include <common/timerange.h>

namespace sand::grain {

  struct point_cloud {
    struct point {
      pos_3d position;
      double amplitude;
    };
    reco::timerange range;
    std::vector<point> points;
    double t() const { return range.best(); }
  };

} // namespace sand::grain

SAND_DATA_COLLECTION(sand::grain, point_cloud, point_clouds)

UFW_DECLARE_UNMANAGED_DATA(sand::grain::point_cloud::point)
