CL_KERNEL(void expectation_sum(__global const float* partial_sums, const uint n_blocks, __global const float* image,
                     __global float* expectation_result)
{
  // Adds the blocks computed by expectation, 16 at a time, then stores the measured / expected ratio of each sensor
  const uint s_idx = get_global_id(0);
  float e_res = 0.f;
  uint block = 0;

  for (; block + 16 <= n_blocks; block += 16) {
    __global const float* p = partial_sums + block * N_SENSORS + s_idx;
    const float p0 = p[0];
    const float p1 = p[N_SENSORS];
    const float p2 = p[2 * N_SENSORS];
    const float p3 = p[3 * N_SENSORS];
    const float p4 = p[4 * N_SENSORS];
    const float p5 = p[5 * N_SENSORS];
    const float p6 = p[6 * N_SENSORS];
    const float p7 = p[7 * N_SENSORS];
    const float p8 = p[8 * N_SENSORS];
    const float p9 = p[9 * N_SENSORS];
    const float p10 = p[10 * N_SENSORS];
    const float p11 = p[11 * N_SENSORS];
    const float p12 = p[12 * N_SENSORS];
    const float p13 = p[13 * N_SENSORS];
    const float p14 = p[14 * N_SENSORS];
    const float p15 = p[15 * N_SENSORS];
    e_res += (((p0 + p1) + (p2 + p3)) + ((p4 + p5) + (p6 + p7)))
           + (((p8 + p9) + (p10 + p11)) + ((p12 + p13) + (p14 + p15)));
  }
  for (; block < n_blocks; ++block) {
    e_res += partial_sums[block * N_SENSORS + s_idx];
  }
  expectation_result[s_idx] = (e_res <= 0.f) ? 0.f : image[s_idx] / e_res;
})
