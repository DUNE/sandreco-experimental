#include <geoinfo/geoinfo.hpp>
#include <geoinfo/grain_info.hpp>
#include <grain/grain.h>
#include <grain/voxels.h>

#include <ufw/config.hpp>
#include <ufw/context.hpp>
#include <ufw/factory.hpp>
#include <ufw/process.hpp>

#include <algorithm>
#include <cmath>

namespace sand::test {

  // Reads back the voxels written by 169_grain_prior.json and verifies that they are exactly the
  // placeholder pattern of prior.py: value(i, j, k) = i + 1000*j + 1000000*k (0-based voxel
  // indices) inside the fiducial volume, 0 outside. The multipliers are larger than any array
  // dimension, so any axis swap or transpose anywhere in the
  // C++ -> ndarray -> python -> ndarray -> voxels -> ROOT chain moves values to positions where
  // they no longer match the encoding, failing this check. The encoding is reproducible here
  // because both sides convert the same exact integer to float32 (round to nearest, even).
  // Also verifies, as test_grain_volumereco does, that the number of voxel slices and their
  // timeranges match the input time slices read back from images_masks.root.
  class test_grain_prior_check : public ufw::process {
   public:
    test_grain_prior_check();
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    float m_voxel_size;
  };

  void test_grain_prior_check::configure(const ufw::config& cfg) {
    m_voxel_size = cfg.at("voxel_size");
    UFW_DEBUG("test_grain_prior_check configured at: {}", fmt::ptr(this));
  }

  test_grain_prior_check::test_grain_prior_check()
    : process({{"prior", "sand::grain::voxels"}, {"slices", "sand::reco::timeranges"}}, {}) {
    UFW_INFO("Creating a test_grain_prior_check process at {}", fmt::ptr(this));
  }

  void test_grain_prior_check::run() {
    const auto& gi = instance<geoinfo>();
    dir_3d voxel_sizes(m_voxel_size, m_voxel_size, m_voxel_size);
    const auto fiducial   = gi.grain().fiducial_voxels(voxel_sizes);
    const auto& prior_in  = get<sand::grain::voxels>("prior");
    const auto& slices_in = get<reco::timeranges>("slices");

    UFW_ASSERT(!prior_in.empty(), "169_grain_prior wrote no voxel slices");
    UFW_ASSERT(fiducial.size().x() < 1000 && fiducial.size().y() < 1000 && fiducial.size().z() < 1000,
               "The index-encoding multipliers of prior.py must exceed every dimension, got {}", fiducial.size());
    UFW_ASSERT(prior_in.size() <= slices_in.size(), "More voxel slices ({}) than input time slices ({})",
               prior_in.size(), slices_in.size());
    auto same_range = [](const reco::timerange& a, const reco::timerange& b) {
      return a.earliest() == b.earliest() && a.best() == b.best() && a.latest() == b.latest();
    };

    auto next_slice = slices_in.begin();
    for (const auto& evt_voxels : prior_in) {
      UFW_ASSERT(!std::isnan(evt_voxels.t()), "Voxel slice has no time range");
      next_slice = std::find_if(next_slice, slices_in.end(),
                                [&](const reco::timerange& s) { return same_range(s, evt_voxels.range); });
      UFW_ASSERT(next_slice != slices_in.end(),
                 "Voxel slice time range {} does not match any input slice, or slices are out of order",
                 evt_voxels.range);
      ++next_slice;

      const auto& amplitudes = evt_voxels.amplitudes;
      UFW_ASSERT(amplitudes.size() == fiducial.size(), "Mismatched size between read-back voxels {} and fiducial {}",
                 amplitudes.size(), fiducial.size());
      amplitudes.for_each([&fiducial](const grain::index_3d& idx, const float& value) {
        const float expected =
            fiducial.at(idx) ? static_cast<float>(idx.x() + 1000 * idx.y() + 1000000 * idx.z()) : 0.0f;
        UFW_ASSERT(value == expected,
                   "Prior value {} at index {} does not match the index-encoded pattern (expected {}): "
                   "an axis was swapped or transposed somewhere in the chain",
                   value, idx, expected);
      });
    }
    UFW_INFO("test_grain_prior_check: {} voxel slices verified against the index-encoded pattern", prior_in.size());
  }

} // namespace sand::test

UFW_REGISTER_PROCESS(sand::test::test_grain_prior_check)
UFW_REGISTER_DYNAMIC_PROCESS_FACTORY(sand::test::test_grain_prior_check)
