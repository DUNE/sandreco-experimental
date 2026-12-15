#pragma once

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <grain/grain.h>
#include <grain/image.h>

namespace sand::pytypes {

  namespace py = pybind11;

  /**
   * Shape of an ndarray for a grain::size_3d: C-order (x, y, z), the same linear order used by
   * grain::voxel_array::linear(), so a C-order ndarray and a voxel_array of the same size can be
   * filled one into the other without transposing.
   */
  inline py::array::ShapeContainer size2shape(grain::size_3d sz) {
    return py::array::ShapeContainer(
        {static_cast<py::ssize_t>(sz.x()), static_cast<py::ssize_t>(sz.y()), static_cast<py::ssize_t>(sz.z())});
  }

  /**
   * The 3x4 affine transform [R|t] as a C-order (3, 4) array of doubles: Transform3D::GetComponents
   * fills its 12 elements row by row, so row r of the array is (m[r][0], m[r][1], m[r][2], m[r][3]),
   * i.e. the rotation row followed by the translation, the usual row-major affine layout.
   */
  inline py::array_t<double, py::array::c_style> xform2ndarray(xform_3d xf) {
    py::array_t<double, py::array::c_style> xform = py::array_t<double>({3, 4});
    auto xform_buf                                = xform.request();
    double* ptr                                   = static_cast<double*>(xform_buf.ptr);
    xf.GetComponents(ptr);
    // TODO apply the z transform of SiPMs
    return xform;
  }

  /**
   * The pixels of one camera image as a C-order (rows, columns, 2) array of doubles: the last axis
   * holds the amplitude and the time_first of each pixel. Only amplitude and time are copied, not
   * the MC truth.
   *
   * grain::pixel_array is stored row-major (linear(x, y) = x * columns + y), so filling it
   * sequentially in C-order puts pixel (x, y) at [x, y, :]: the first axis is the pixel_array row
   * index, the second its column index.
   */
  inline py::array_t<double, py::array::c_style> pixels2ndarray(const grain::pixel_array<grain::pixel>& pixels) {
    py::array_t<double, py::array::c_style> image(py::array::ShapeContainer(
        {static_cast<py::ssize_t>(pixels.rows()), static_cast<py::ssize_t>(pixels.columns()), 2}));
    auto buf    = image.request();
    double* ptr = static_cast<double*>(buf.ptr);
    for (auto it = pixels.begin(); it != pixels.end(); ++it) {
      *ptr++ = it->amplitude;
      *ptr++ = it->time_first;
    }
    return image;
  }

  /**
   * A grain::voxel_array<float> from a C-order (x, y, z) float32 ndarray, e.g. returned by the
   * python module of a prior_wrapper. The C-order (x, y, z) layout of the ndarray matches the
   * linear(i) order of voxel_array, so no transpose is needed.
   */
  inline grain::voxel_array<float> ndarray2voxels(const py::array_t<float>& array) {
    if (array.ndim() != 3 || !(array.flags() & py::array::c_style)) {
      UFW_ERROR("sand::pytypes::ndarray2voxels: expected a 3D C-contiguous float32 array.");
    }
    // TODO this is an expensive copy
    grain::size_3d sz(array.shape(0), array.shape(1), array.shape(2));
    return grain::voxel_array<float>(sz, static_cast<const float*>(array.data()));
  }

} // namespace sand::pytypes