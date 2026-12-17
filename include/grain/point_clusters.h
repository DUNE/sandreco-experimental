#pragma once

#include <common/hit.h>
#include <common/sand.h>
#include <common/timerange.h>
#include <grain/point_cloud.h>

namespace sand::grain {

  class point_cluster : public reco::hit {
   public:
    /// @brief Default constuctor produces an invalid cluster, required by ROOT, do not use
    point_cluster() : reco::hit(pos_3d(0.0, 0.0, 0.0), dir_3d(0.0, 0.0, 0.0), reco::timerange(0.0, 0.0), 0.0) {}
    point_cluster(const pos_3d& c, const dir_3d& d, const reco::timerange& t, double w,
                  const std::vector<point_cloud::point>& points)
      : reco::hit(c, d, t, w), m_clusterized_points(points) {}
    const std::vector<point_cloud::point>& points() const { return m_clusterized_points; }

   private:
    std::vector<point_cloud::point> m_clusterized_points;
  };

  struct event_point_clusters {
    reco::timerange range;
    std::vector<point_cluster> clusters;

    double t() const { return range.best(); }
  };

} // namespace sand::grain

SAND_DATA_COLLECTION(sand::grain, event_point_clusters, point_clusters)

// For dictionaries
UFW_DECLARE_UNMANAGED_DATA(sand::grain::point_cluster)