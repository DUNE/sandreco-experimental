"""Placeholder "time-based prior" for the sand::grain::prior_wrapper test.

It computes no physics: instead it encodes each voxel's 3D index into its value,
value(i, j, k) = i + 1000*j + 1000000*k (0-based), inside the fiducial volume and 0
outside, so the framework test can verify the whole C++ -> ndarray -> python ->
ndarray -> voxels -> ROOT chain for orientation. The multipliers are larger than any
array dimension (checked below), so any axis swap or transpose moves values to
positions where they no longer match the encoding. The same encoding is reproduced
by the read-back check in tests/framework/171_modules/test_grain_prior_check.cpp.
"""

import json

import numpy as np

voxel_size = 0


def configure(jstr):
    global voxel_size
    cfg = json.loads(jstr)
    voxel_size = cfg["voxel_size"]
    print(f"prior.py: configured with voxel size {voxel_size} mm")


def run(fiducial, transforms, images):
    print(f"prior.py: fiducial shape {fiducial.shape}, {len(transforms)} transforms, {len(images)} images")
    for name, image in images.items():
        print(f"prior.py: image for camera {name}, shape {image.shape}")
    nx, ny, nz = fiducial.shape
    assert max(nx, ny, nz) < 1000, "the index-encoding multipliers must exceed every dimension"
    i = np.arange(nx, dtype=np.int64).reshape(nx, 1, 1)
    j = np.arange(ny, dtype=np.int64).reshape(1, ny, 1)
    k = np.arange(nz, dtype=np.int64).reshape(1, 1, nz)
    encoded = i + 1000 * j + 1000000 * k
    # float32: prior_wrapper casts the result to a grain::voxel_array<float>
    return np.where(fiducial != 0, encoded, 0).astype(np.float32)