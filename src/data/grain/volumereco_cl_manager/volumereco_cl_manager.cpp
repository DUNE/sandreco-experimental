#include <geoinfo/grain_info.hpp>
#include <hdf5/hdf5.hpp>
#include <volumereco_cl_manager.hpp>

#include <ufw/context.hpp>

#include <unistd.h>

namespace sand::grain {

  volumereco_cl_manager::volumereco_cl_manager(const ufw::config& cfg)
    : r_platform(ufw::context::current()->instance<cl::platform>()) {
    m_n_devices  = r_platform.devices().size();
    m_voxel_size = cfg.at("voxel_size");
    configure_invert_matrix();
    configure_multiply_matrices();
    configure_multiply_matrices_in_place();
    configure_add_matrices_in_place();
    const auto& gi       = ufw::context::current()->instance<geoinfo>();
    m_fiducial           = gi.grain().fiducial_voxels(sand::dir_3d(m_voxel_size, m_voxel_size, m_voxel_size));
    m_voxels_count       = m_fiducial.size().x() * m_fiducial.size().y() * m_fiducial.size().z();
    m_pixels_count       = gi.grain().at(0).sipm_active_areas.size();
    UFW_ASSERT(m_pixels_count % 4 == 0, "The kernels need a multiple of 4 sensors per camera, not {}", m_pixels_count);
    // This kernel is compiled for a given number of sensors. The kernels that read the weights depend also on their type:
    // see load_weights()
    configure_expectation_sum();
    size_t voxels_bytes = m_voxels_count * sizeof(float);
    UFW_INFO("Will allocate {} MB for voxel buffers", voxels_bytes / 1024 / 1024);
    m_sensitivity_matrix_buffers          = std::vector<sand::cl::buffer>(m_n_devices);
    m_inverted_sensitivity_matrix_buffers = std::vector<sand::cl::buffer>(m_n_devices);
    m_expectation_buffers                 = std::vector<sand::cl::buffer>(m_n_devices);
    m_maximization_buffers                = std::vector<sand::cl::buffer>(m_n_devices);
    m_previous_amplitude_buffers          = std::vector<sand::cl::buffer>(m_n_devices);
    m_normalized_amplitude_buffers        = std::vector<sand::cl::buffer>(m_n_devices);
    // TODO: see if any of these can gain CL_MEM_HOST_NO_ACCESS
    for (size_t idev = 0; idev < m_n_devices; ++idev) {
      m_sensitivity_matrix_buffers[idev].allocate<CL_MEM_READ_ONLY>(r_platform.context(), voxels_bytes);
      m_inverted_sensitivity_matrix_buffers[idev].allocate<CL_MEM_READ_WRITE>(r_platform.context(), voxels_bytes);
      m_expectation_buffers[idev].allocate<CL_MEM_READ_WRITE>(r_platform.context(), m_pixels_count * sizeof(float));
      m_maximization_buffers[idev].allocate<CL_MEM_READ_WRITE>(r_platform.context(), voxels_bytes);
      m_previous_amplitude_buffers[idev].allocate<CL_MEM_READ_WRITE>(r_platform.context(), voxels_bytes);
      m_normalized_amplitude_buffers[idev].allocate<CL_MEM_READ_WRITE>(r_platform.context(), voxels_bytes);
    }
  }

  void volumereco_cl_manager::allocate_weights() {
    const auto& gi       = ufw::context::current()->instance<geoinfo>();
    size_t voxels_bytes  = m_voxels_count * sizeof(float);
    size_t weights_bytes = m_voxels_count * m_pixels_count * (m_uint16_weights ? sizeof(cl_ushort) : sizeof(float));
    UFW_INFO("Will allocate {} MB for each system_matrix buffer", weights_bytes / 1024 / 1024);
    // Release the previous weights, if any
    m_system_matrix_buffers.clear();
    m_row_scale_buffers.clear();
    for (const auto& camera : gi.grain().mask_cameras()) {
      m_system_matrix_buffers[camera.id].allocate<CL_MEM_READ_ONLY>(r_platform.context(), weights_bytes);
      m_row_scale_buffers[camera.id].allocate<CL_MEM_READ_ONLY>(r_platform.context(), voxels_bytes);
    }
    m_partial_expectation_buffers = std::vector<sand::cl::buffer>(m_n_devices);
    for (auto& partial_expectation : m_partial_expectation_buffers) {
      partial_expectation.allocate<CL_MEM_READ_WRITE>(r_platform.context(),
                                                      expectation_blocks() * m_pixels_count * sizeof(float));
    }
  }

  void volumereco_cl_manager::load_weights(sand::hdf5::ndarray& weights) {
    const auto weights_dim_tmp = weights.range(weights.datasets().front());
    const size_4d weights_shape(weights_dim_tmp[0], weights_dim_tmp[1], weights_dim_tmp[2], weights_dim_tmp[3]);

    // Check that voxel shape matches between geometry and weights
    UFW_ASSERT(weights_shape.X() == m_fiducial.size().x() && weights_shape.Y() == m_fiducial.size().y() &&
               weights_shape.Z() == m_fiducial.size().z() && weights_shape.T() == m_pixels_count,
               "hdf5 voxels shape: {}. Geometry voxels shape: {}, {}.", weights_shape, m_fiducial.size(), m_pixels_count);

    // The weights are either 32-bit floats or 16-bit integers to be multiplied by the scale of their voxel
    m_uint16_weights = weights_dim_tmp.type() == H5::PredType::NATIVE_UINT16;
    UFW_ASSERT(m_uint16_weights || weights_dim_tmp.type() == H5::PredType::NATIVE_FLOAT,
               "The weights must be 32-bit floats or unsigned 16-bit integers.");
    UFW_INFO("Loading {} weights", m_uint16_weights ? "16-bit integer" : "32-bit float");
    m_voxels_per_block = m_uint16_weights ? s_voxels_per_block_uint16 : s_voxels_per_block_float;
    configure_expectation();
    configure_maximization();
    allocate_weights();

    // Calculate combined sensitivity matrix
    std::vector<float> accumulate_sensitivity(m_voxels_count, 0.f);
    for (const auto& camera : weights.datasets()) {
      const auto camera_id = static_cast<channel_id::link_t>(std::stoi(weights.attribute(camera, "camera_id")));
      UFW_DEBUG("Loading camera {} with id {}", camera, camera_id);
      UFW_ASSERT(weights.range(camera).type() == weights_dim_tmp.type(), "Camera {} has weights of another type.",
                 camera);
      auto& system_buf = m_system_matrix_buffers.at(camera_id);
      auto mapped_ptr  = system_buf.map(r_platform.queues()[camera_id % m_n_devices]);
      weights.read(camera, mapped_ptr.get());
      // Sensitivity matrix is system matrix summed over the sensors
      std::vector<float> sensitivity;
      std::vector<float> row_scale(m_voxels_count);
      if (m_uint16_weights) {
        const std::string scale_name = "row_scale/" + camera;
        const auto scale_dim         = weights.range(scale_name);
        UFW_ASSERT(scale_dim.flat_size() == m_voxels_count && scale_dim.type() == H5::PredType::NATIVE_FLOAT,
                   "{} must contain a 32-bit float for each voxel.", scale_name);
        weights.read(scale_name, row_scale);
        sensitivity = get_sensitivity_from_system_matrix(static_cast<cl_ushort*>(mapped_ptr.get()), weights_shape);
        std::transform(sensitivity.begin(), sensitivity.end(), row_scale.begin(), sensitivity.begin(),
                       std::multiplies<float>());
      } else {
        sensitivity = get_sensitivity_from_system_matrix(static_cast<float*>(mapped_ptr.get()), weights_shape);
        // Weights are never negative: a null sum means that no sensor of this camera sees the voxel
        std::transform(sensitivity.begin(), sensitivity.end(), row_scale.begin(),
                       [](float s) { return s > 0.f ? 1.f : 0.f; });
      }
      UFW_ASSERT(accumulate_sensitivity.size() == sensitivity.size(), "sizes differ: {}, {}",
                 accumulate_sensitivity.size(), sensitivity.size());
      std::transform(accumulate_sensitivity.begin(), accumulate_sensitivity.end(), sensitivity.begin(),
                     accumulate_sensitivity.begin(), std::plus<float>());
      m_row_scale_buffers.at(camera_id).write(row_scale, r_platform.queues()[camera_id % m_n_devices]).wait();
    }
    wait();
    // Transfer combined sensitivity matrix and generate its inverse (1/element, not the matrix inverse)
    cl::NDRange global_size(m_fiducial.size().x(), m_fiducial.size().y(), m_fiducial.size().z());
    for (size_t idev = 0; idev < m_n_devices; ++idev) {
      cl::Event write = m_sensitivity_matrix_buffers[idev].write(accumulate_sensitivity, r_platform.queues()[idev]);
      m_inverted_sensitivity_matrix_buffers[idev];
      enqueue_on_device_after_with_args(
          m_invert_matrix_kernel, idev, cl::NullRange, global_size, cl::NullRange, {write},
          /* kernel args */
          m_sensitivity_matrix_buffers[idev], m_inverted_sensitivity_matrix_buffers[idev]);
    }
    wait();
  }

  void volumereco_cl_manager::configure_expectation() {
    const char* expectation_kernel_src =
#include "cl_src/expectation.cl"
        ;
    const std::string constants =
        fmt::format("#define WEIGHT4 {}\n#define N_SENSORS {}\n#define VOXELS_PER_BLOCK {}\n",
                    m_uint16_weights ? "ushort4" : "float4", m_pixels_count, m_voxels_per_block);
    r_platform.build_program(m_expectation_program, (constants + expectation_kernel_src).c_str());
    m_expectation_kernel = cl::Kernel(m_expectation_program, "expectation");
  }

  void volumereco_cl_manager::configure_expectation_sum() {
    const char* expectation_sum_kernel_src =
#include "cl_src/expectation_sum.cl"
        ;
    const std::string constants = fmt::format("#define N_SENSORS {}\n", m_pixels_count);
    r_platform.build_program(m_expectation_sum_program, (constants + expectation_sum_kernel_src).c_str());
    m_expectation_sum_kernel = cl::Kernel(m_expectation_sum_program, "expectation_sum");
  }

  void volumereco_cl_manager::configure_maximization() {
    const char* maximization_kernel_src =
#include "cl_src/maximization.cl"
        ;
    const std::string constants =
        fmt::format("#define WEIGHT4 {}\n#define N_SENSORS {}\n"
                    "#define ITEMS_PER_VOXEL {}\n#define VOXELS_PER_GROUP {}\n",
                    m_uint16_weights ? "ushort4" : "float4", m_pixels_count, s_items_per_voxel, s_voxels_per_group);
    r_platform.build_program(m_maximization_program, (constants + maximization_kernel_src).c_str());
    m_maximization_kernel = cl::Kernel(m_maximization_program, "maximization");
  }

  void volumereco_cl_manager::configure_invert_matrix() {
    const char* invert_matrix_kernel_src =
#include "cl_src/invert_matrix.cl"
        ;
    r_platform.build_program(m_invert_matrix_program, invert_matrix_kernel_src);
    m_invert_matrix_kernel = cl::Kernel(m_invert_matrix_program, "invert_matrix");
  }

  void volumereco_cl_manager::configure_multiply_matrices() {
    const char* multiply_matrices_kernel_src =
#include "cl_src/multiply_matrices.cl"
        ;
    r_platform.build_program(m_multiply_matrices_program, multiply_matrices_kernel_src);
    m_multiply_matrices_kernel = cl::Kernel(m_multiply_matrices_program, "multiply_matrices");
  }

  void volumereco_cl_manager::configure_multiply_matrices_in_place() {
    const char* multiply_matrices_in_place_kernel_src =
#include "cl_src/multiply_matrices_in_place.cl"
        ;
    r_platform.build_program(m_multiply_matrices_in_place_program, multiply_matrices_in_place_kernel_src);
    m_multiply_matrices_in_place_kernel =
        cl::Kernel(m_multiply_matrices_in_place_program, "multiply_matrices_in_place");
  }

  void volumereco_cl_manager::configure_add_matrices_in_place() {
    const char* add_matrices_in_place_kernel_src =
#include "cl_src/add_matrices_in_place.cl"
        ;
    r_platform.build_program(m_add_matrices_in_place_program, add_matrices_in_place_kernel_src);
    m_add_matrices_in_place_kernel = cl::Kernel(m_add_matrices_in_place_program, "add_matrices_in_place");
  }

  template <typename T>
  std::vector<float> volumereco_cl_manager::get_sensitivity_from_system_matrix(const T* system_matrix,
                                                                               size_4d dimensions) {
    std::vector<float> sensitivity_matrix(dimensions.X() * dimensions.Y() * dimensions.Z(), 0.f);
    // sum over the sensor axis
    for (std::size_t d0 = 0; d0 < dimensions.X(); ++d0) {
      for (std::size_t d1 = 0; d1 < dimensions.Y(); ++d1) {
        for (std::size_t d2 = 0; d2 < dimensions.Z(); ++d2) {
          double sum{0.f};
          std::size_t voxel_index = (d0 * dimensions.Y() + d1) * dimensions.Z() + d2;
          for (std::size_t d3 = 0; d3 < dimensions.T(); ++d3) {
            sum += system_matrix[voxel_index * dimensions.T() + d3];
          }
          sensitivity_matrix[voxel_index] = sum;
        }
      }
    }
    return sensitivity_matrix;
  }

  void volumereco_cl_manager::wait() {
    for (const auto& queue : r_platform.queues()) {
      queue.finish();
    }
  }

} // namespace sand::grain
