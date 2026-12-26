CL_KERNEL(__attribute__((reqd_work_group_size(ITEMS_PER_VOXEL, 1, 1)))
void maximization(__global const WEIGHT4* system_matrix, __global const float* row_scale, __global const float* inverted_sensitivity_matrix,
                  __global const float4* expectation_input, const uint n_voxels, __global float* maximization_result, __local float* sums)
{
  // Each work-group handles VOXELS_PER_GROUP consecutive voxels: its work-items share the sensors of each voxel,
  // then add their contributions in pairs in local memory.
  const uint first = get_group_id(0) * VOXELS_PER_GROUP;
  const uint item = get_local_id(0);

  for (uint k = 0; k < VOXELS_PER_GROUP; ++k) {
    const uint v_idx = first + k;
    float4 sum = (float4)(0.f);
    if (v_idx < n_voxels && row_scale[v_idx] != 0.f) {
      for (uint s = item; s < N_SENSORS / 4; s += ITEMS_PER_VOXEL) { // sensor loop, 4 at a time
        sum = fma(convert_float4(system_matrix[v_idx * (N_SENSORS / 4) + s]), expectation_input[s], sum);
      }
    }
    sums[k * ITEMS_PER_VOXEL + item] = (sum.x + sum.y) + (sum.z + sum.w);
  }
  for (uint n = ITEMS_PER_VOXEL / 2; n > 0; n >>= 1) {
    barrier(CLK_LOCAL_MEM_FENCE);
    if (item < n) {
      for (uint k = 0; k < VOXELS_PER_GROUP; ++k) {
        sums[k * ITEMS_PER_VOXEL + item] += sums[k * ITEMS_PER_VOXEL + item + n];
      }
    }
  }
  barrier(CLK_LOCAL_MEM_FENCE);
  // Add to result coming from other cameras (same GPU queue)
  for (uint k = item; k < VOXELS_PER_GROUP; k += ITEMS_PER_VOXEL) {
    const uint v_idx = first + k;
    if (v_idx < n_voxels) {
      maximization_result[v_idx] += sums[k * ITEMS_PER_VOXEL] * row_scale[v_idx] * inverted_sensitivity_matrix[v_idx];
    }
  }
})
