CL_KERNEL(void multiply_matrices(__global const float* matrix_a, __global const float* matrix_b, __global float* product)
{
  const uint v_idx = get_global_id(0);  //voxel idx
  product[v_idx] = matrix_a[v_idx] * matrix_b[v_idx];
})
