#include <ocl/ocl.hpp>

#include <volumereco_cl_manager/volumereco_cl_manager.hpp>

#include <vector>

#include <hdf5/hdf5.hpp>
#include <common/sand.h>
#include <common/timeslicer.h>
#include <grain/grain.h>
#include <grain/image.h>
#include <grain/voxels.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

namespace sand::grain {

  /**
   * \class sand::grain::volumereco
   *
   * \brief Reconstructs the 3D distribution of the scintillation photons emitted in GRAIN from the mask camera images.
   *
   * This process combines the images (`images` input) of all the coded aperture cameras in each time slice (`slices` input)
   * and estimates the number of photons emitted in each voxel of the fiducial volume (`photon_amplitudes` output).
   * It uses an iterative Maximum Likelihood Expectation Maximization algorithm (ML-EM), starting from a uniform distribution;
   * the computations are performed on GPU (if available). Time slices without images are skipped.
   * The voxel weights are computed beforehand by `sand::grain::mask_weights_computation` and loaded once, in `configure()`.
   * The voxel size is a parameter of `sand::grain::volumereco_cl_manager` and must match the one of the weights.
   * See `volumereco.md` for the algorithm, the format of the weights and the computing resources.
   *
   * \subsection Configuration
   * | Parameter Name   | Type  | Unit            | Required/Default | Description                                                           |
   * |------------------|-------|-----------------|------------------|-----------------------------------------------------------------------|
   * | `max_iterations` | uint  |                 | Required         | Number of iterations, always all executed.                            |
   * | `pde`            | float | ratio (0.0-1.0] | Required         | Photon detection efficiency, if not already included in the weights.  |
   * | `write_to_hdf5`  | bool  |                 | Default: true    | Also write the reconstructed volumes to the `score_writer` HDF5 file. |
   *
   * \subsection Dependencies
   * | Type                                 | Comment                                                                                |
   * |--------------------------------------|----------------------------------------------------------------------------------------|
   * | `sand::grain::volumereco_cl_manager` | OpenCL kernels, device buffers and voxel weights                                       |
   * | `sand::hdf5::ndarray`                | `angle_reader`: input weights; `score_writer`: output, only if `write_to_hdf5` is true |
   *
   * \subsection Requirements
   * | Name     | Type                     | Comment                                  |
   * |----------|--------------------------|------------------------------------------|
   * | `images` | `sand::grain::images`    | Camera images                            |
   * | `slices` | `sand::reco::timeranges` | Time slices to reconstruct, time ordered |
   *
   * \subsection Products
   * | Name                | Type                  | Comment                                                                  |
   * |---------------------|-----------------------|--------------------------------------------------------------------------|
   * | `photon_amplitudes` | `sand::grain::voxels` | Number of photons emitted in each voxel, for each time slice with images |
   */
  
  class volumereco : public ufw::process {
   public:
    volumereco();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    template <typename T>
    std::vector<T> get_sensitivity_from_system_matrix(const T* p_system_matrix, size_4d dimensions);
    static constexpr size_t s_max_platforms = 4;
    size_t m_n_devices;
    size_t m_max_iterations;
    float m_pde;
    bool m_write_to_hdf5;
    std::vector<cl::buffer> m_image_buffers; // One per camera
  };

  void volumereco::configure(const ufw::config& cfg) {
    process::configure(cfg);
    m_max_iterations = cfg.at("max_iterations");
    m_pde            = cfg.at("pde");
    m_write_to_hdf5  = cfg.value("write_to_hdf5", true);
    auto& cl_manager = instance<volumereco_cl_manager>();
    m_n_devices      = cl_manager.platform().devices().size();
    auto& array      = instance<sand::hdf5::ndarray>("angle_reader");
    cl_manager.load_weights(array);
    // Buffers for images
    m_image_buffers = std::vector<sand::cl::buffer>(array.datasets().size());
    for (auto& image_buffer : m_image_buffers) {
      image_buffer.allocate<CL_MEM_READ_WRITE>(cl_manager.platform().context(),
                                               cl_manager.pixels_count() * sizeof(float));
    }
  }

  volumereco::volumereco()
    : process({{"images", "sand::grain::images"}, {"slices", "sand::reco::timeranges"}},
              {{"photon_amplitudes", "sand::grain::voxels"}}) {}

  void volumereco::run() {
    const auto& images_in      = get<images>("images");
    const auto& slices_in      = get<reco::timeranges>("slices");
    auto& photon_amplitude_out = set<voxels>("photon_amplitudes");
    auto& cl_manager           = instance<volumereco_cl_manager>();

    const auto fiducial    = cl_manager.fiducial();
    const size_t n_voxels  = fiducial.size().x() * fiducial.size().y() * fiducial.size().z();
    const size_t n_sensors = cl_manager.pixels_count();
    const cl::NDRange voxel_shape(fiducial.size().x(), fiducial.size().y(), fiducial.size().z());
    const cl::NDRange sensors_shape(n_sensors);

    std::vector<float> starting_score(n_voxels, 1.f);
    std::vector<float> starting_maximization(n_voxels, 0.f);

    int i_event_in_spill{0};
    reco::timeslicer ts(slices_in);
    auto slices = ts.slice(images_in.begin(), images_in.end());
    for (auto& slice : slices) {
      auto& out = photon_amplitude_out.emplace_back();
      out.range = slice;
      if (!slice.empty()) {
        for (const auto& image : slice) {
          // Sharing load evenly among GPUs, assuming camera ids range [0, n_cameras -1]
          const size_t idev = image.camera_id % m_n_devices;
          UFW_DEBUG("Image id: {}, processing on device {}", image.camera_id, idev);
          // Copy data to device buffer. The array is a temporary: wait for the copy before it is destroyed
          m_image_buffers[image.camera_id]
              .write(image.amplitude_array<float>().data(),
                     cl_manager.platform().queues()[image.camera_id % m_n_devices])
              .wait();
          // Start with uniform voxel score distribution
          cl_manager.previous_amplitudes()[image.camera_id % m_n_devices].write(
              starting_score.data(), cl_manager.platform().queues()[image.camera_id % m_n_devices]);
        }
        for (int iteration = 0; iteration < m_max_iterations; ++iteration) {
          UFW_DEBUG("Iteration: {}", iteration);
          // Fill maximization buffers with 0
          for (size_t idev = 0; idev < m_n_devices; ++idev) {
            cl_manager.maximization_buffers()[idev].write(starting_maximization, cl_manager.platform().queues()[idev]);
          }
          // Multiply amplitudes by inverted_sensitivity_matrix once, instead of doing it for each weight
          for (size_t idev = 0; idev < m_n_devices; ++idev) {
            cl_manager.enqueue_on_device_with_args(
                cl_manager.multiply_matrices(), idev, cl::NullRange, cl::NDRange(n_voxels), cl::NullRange,
                /*kernel args*/
                cl_manager.previous_amplitudes()[idev], cl_manager.inverted_sensitivity()[idev],
                cl_manager.normalized_amplitudes()[idev]);
          }
          cl_manager.wait();
          for (const auto& image : slice) {
            const size_t idev = image.camera_id % m_n_devices;
            // Expectation step: sum over blocks of voxels...
            cl::Event ev_expectation_kernel_execution = cl_manager.enqueue_on_device_with_args(
                cl_manager.expectation(), idev, cl::NullRange, cl_manager.expectation_global_range(),
                cl_manager.expectation_local_range(),
                /*kernel args*/
                cl_manager.system_matrix(image.camera_id), cl_manager.row_scale(image.camera_id),
                cl_manager.normalized_amplitudes()[idev], static_cast<cl_uint>(n_voxels),
                cl_manager.partial_expectation_buffers()[idev]);

            // ...then add the blocks together and divide the image by the result
            cl::Events expectation_sum_wait_for{ev_expectation_kernel_execution};
            cl::Event ev_expectation_sum_kernel_execution = cl_manager.enqueue_on_device_after_with_args(
                cl_manager.expectation_sum(), idev, cl::NullRange, sensors_shape, cl::NullRange,
                expectation_sum_wait_for,
                /*kernel args*/
                cl_manager.partial_expectation_buffers()[idev], static_cast<cl_uint>(cl_manager.expectation_blocks()),
                m_image_buffers[image.camera_id], cl_manager.expectation_buffers()[idev]);

            // Maximization step
            cl::Events maximization_wait_for{ev_expectation_sum_kernel_execution};
            cl::Event ev_maximization_kernel_execution = cl_manager.enqueue_on_device_after_with_args(
                cl_manager.maximization(), idev, cl::NullRange, cl_manager.maximization_global_range(),
                cl_manager.maximization_local_range(), maximization_wait_for,
                /*kernel args*/
                cl_manager.system_matrix(image.camera_id), cl_manager.row_scale(image.camera_id),
                cl_manager.inverted_sensitivity()[idev], cl_manager.expectation_buffers()[idev],
                static_cast<cl_uint>(n_voxels), cl_manager.maximization_buffers()[idev],
                cl_manager.maximization_local_sums());
          }
          // Be sure that all GPU computations are completed
          cl_manager.wait();
          // Now we have n_devices results from maximization step that need to be summed together
          for (size_t idev = 1; idev < m_n_devices; ++idev) {
            cl::Event ev_add_matrices_in_place = cl_manager.enqueue_on_device_with_args(
                cl_manager.add_matrices_in_place(), 0, cl::NullRange, voxel_shape, cl::NullRange,
                /*kernel args*/
                cl_manager.maximization_buffers()[0], cl_manager.maximization_buffers()[idev]);
            cl_manager.platform().queues()[0].finish();
          }
          // Update amplitudes
          for (size_t idev = 0; idev < m_n_devices; ++idev) {
            cl::Event ev_multiply_matrices_in_place = cl_manager.enqueue_on_device_with_args(
                cl_manager.multiply_matrices_in_place(), idev, cl::NullRange, voxel_shape, cl::NullRange,
                /*kernel args*/
                cl_manager.previous_amplitudes()[idev], cl_manager.maximization_buffers()[0], 1.0f);
          }
          cl_manager.wait();
        }
        // Before saving the output, the amplitudes must be multiplied by inverted_sensitivity_matrix
        cl::Event ev_multiply_matrices_in_place = cl_manager.enqueue_on_device_with_args(
            cl_manager.multiply_matrices_in_place(), 0, cl::NullRange, voxel_shape, cl::NullRange,
            /*kernel args*/
            cl_manager.previous_amplitudes()[0], cl_manager.inverted_sensitivity()[0], 1.0f / m_pde);
        // Retrieve voxel score
        out.amplitudes= voxel_array<float>(fiducial.size());
        cl_manager.previous_amplitudes()[0].read(out.amplitudes, cl_manager.platform().queues()[0],
                                                 0, -1, {ev_multiply_matrices_in_place});

        cl_manager.wait();
      } else {
        UFW_DEBUG("Event {} slice {} has no images.", ufw::context::current()->id(), i_event_in_spill);
        out.amplitudes = voxel_array<float>(fiducial.size(), 0.0);
      }

      // Write to hdf5
      if (m_write_to_hdf5) {
        UFW_INFO("Write hdf5 for event {} slice {}", ufw::context::current()->id(), i_event_in_spill);
        auto& score_writer = instance<sand::hdf5::ndarray>("score_writer");
        sand::hdf5::ndarray::ndrange range({fiducial.size().x(), fiducial.size().y(), fiducial.size().z()});
        range.set_type(H5::PredType::NATIVE_FLOAT);
        score_writer.write(std::to_string(ufw::context::current()->id()) + std::string("_")
                               + std::to_string(i_event_in_spill),
                           range, out.amplitudes.data());
      } else {
        UFW_INFO("Processed event {} slice {}", ufw::context::current()->id(), i_event_in_spill);
      }
      i_event_in_spill++;
    }
  }
} // namespace sand::grain

UFW_REGISTER_PROCESS(sand::grain::volumereco)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::grain::volumereco)
