#pragma once

#include <common/data.h>
#include <common/timerange.h>
#include <grain/grain.h>

namespace sand::grain {

  struct voxel_slice {
    reco::timerange range;
    voxel_array<float> amplitudes;

    double t() const { return range.best(); }
  };

} // namespace sand::grain

SAND_DATA_COLLECTION(sand::grain, voxel_slice, voxels)

UFW_DECLARE_UNMANAGED_DATA(sand::grain::voxel_array<float>)
