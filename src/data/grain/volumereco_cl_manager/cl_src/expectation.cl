CL_KERNEL(__attribute__((reqd_work_group_size(N_SENSORS / 4, 1, 1)))
void expectation(__global const WEIGHT4* system_matrix, __global const float* row_scale, __global const float* normalized_amplitude,
                 const uint n_voxels, __global float4* partial_sums)
{
  // Each work-group sums a block of consecutive voxels, each work-item handles 4 neighbouring sensors, so that the
  // system matrix is read in memory order. The blocks are added together by expectation_sum.
  const uint block = get_group_id(0);
  const uint item = get_local_id(0);
  const uint last = min((block + 1) * VOXELS_PER_BLOCK, n_voxels);
  float4 sum = (float4)(0.f);

  for (uint v_idx = block * VOXELS_PER_BLOCK; v_idx < last; ++v_idx) {
    const float amplitude = normalized_amplitude[v_idx] * row_scale[v_idx];
    if (amplitude == 0.f) continue; // nothing to add: no need to read the matrix
    sum = fma(convert_float4(system_matrix[v_idx * (N_SENSORS / 4) + item]), (float4)(amplitude), sum);
  }
  partial_sums[block * (N_SENSORS / 4) + item] = sum;
})
