# Volumereco

`sand::grain::volumereco` reconstructs the 3D distribution of the scintillation photons emitted in GRAIN from the
images of the coded aperture (mask) cameras. It is an iterative, GPU-accelerated implementation of the Maximum
Likelihood Expectation Maximization algorithm (ML-EM): it looks for the photon source distribution that is most
consistent with the data of all the cameras at once.

The work is split between two modules:

| Module | Role |
| ------ | ------ |
| `sand::grain::volumereco` (`src/processes/grain/volumereco`) | the process: loops over time slices and iterations |
| `sand::grain::volumereco_cl_manager` (`src/data/grain/volumereco_cl_manager`) | global data: compiles the OpenCL kernels, allocates the device buffers, loads the weights |

## Where it sits in the chain

```mermaid
flowchart LR
    weights["mask_weights_computation
(once per geometry and voxel size)"] -->|"HDF5 file"| reco["volumereco"]
    digi["detector_response_fast"] -->|"digi"| slicer["spill_slicer"]
    slicer -->|"images, timeranges"| reco
    reco -->|"voxels"| next["voxels_to_point_cloud,
mask_voxel_calorimetry"]
```

## Input

| Variable | Type | Content |
| ------ | ------ | ------ |
| `images` | `sand::grain::images` | camera images, produced by `spill_slicer` |
| `slices` | `sand::reco::timeranges` | time slices, produced by `spill_slicer`; they must be sorted in time |

The voxel weights are read from the `sand::hdf5::ndarray` instance called `angle_reader`, see [Weights](#weights).

## Output

| Variable | Type | Content |
| ------ | ------ | ------ |
| `photon_amplitudes` | `sand::grain::voxels` | for each time slice, its time range and the number of photons emitted in each voxel |

Slices without any image are skipped, so there can be fewer output elements than input slices: match them by time
range, not by position.

If `write_to_hdf5` is true, each volume is also written to the `sand::hdf5::ndarray` instance called `score_writer`, as
a float dataset of shape `(x, y, z)` named `<event id>_<n>`, where `n` counts the reconstructed slices of the event from 0.

## Configuration

`sand::grain::volumereco`:

| Parameter | Type | Required/Default | Description |
| ------ | ------ | ------ | ------ |
| `max_iterations` | uint | Required | Number of iterations. It is always reached: there is no convergence test. |
| `pde` | float | Required | Photon detection efficiency; the final amplitudes are divided by it. |
| `write_to_hdf5` | bool | Default: true | Also write the volumes to `score_writer`. |

`mask_weights_computation` does not apply the photon detection efficiency to the weights, so it has to be given here. Use
1.0 if the weights already contain it, or if the images were simulated with full efficiency.

`sand::grain::volumereco_cl_manager`:

| Parameter | Type | Unit | Required/Default | Description |
| ------ | ------ | ------ | ------ | ------ |
| `voxel_size` | float | mm | Required | Voxel side. It must be the one used to compute the weights. |

`sand::cl::platform`:

| Parameter | Type | Required/Default | Description |
| ------ | ------ | ------ | ------ |
| `max_gpus` | uint | Default: no limit | Maximum number of devices to use. |
| `accept_fallback` | bool | Default: true | Run on the CPU if there is no GPU. |

Example, with the parts that concern this process only. A complete one is `tests/framework/170_grain_volumereco.json`.

```json
"globals" : {
  "sand::cl::platform" : {},
  "sand::grain::volumereco_cl_manager" : { "voxel_size" : 15.0 },
  "sand::root_tgeomanager" : { "geometry" : "events.edep.root" },
  "sand::geoinfo" : { "grain" : { "inner_geometry" : "gdml-masks" } },
  "sand::grain::geant_gdml_parser" : {
    "gdml-masks" : { "path" : "geometries/grain/grain-masks_3mm_32x32/main.gdml" }
  },
  "sand::hdf5::ndarray" : {
    "angle_reader" : { "uri" : "voxel_weights_15mm.h5", "io" : "read" },
    "score_writer" : { "uri" : "volumereco_15mm.h5", "io" : "overwrite" }
  }
}
```

```json
{
  "sand::grain::volumereco" : { "max_iterations" : 200, "pde" : 1.0, "write_to_hdf5" : true },
  "reqs" : { "images" : "grain_images", "slices" : "grain_timeranges" },
  "prods" : { "photon_amplitudes" : "grain_lightmap" }
}
```

## Algorithm

The fiducial volume is divided into voxels, and the unknowns are the numbers of photons `lambda(j)` emitted in each voxel
`j`. In the formulas, `s` runs over the sensors of all the cameras:

| Symbol | Meaning |
| ------ | ------ |
| `h(s)` | number of photons measured by sensor `s`, from the images |
| `w(j,s)` | weight: probability that a photon emitted in voxel `j` reaches sensor `s` |
| `S(j) = sum_s w(j,s)` | sensitivity: probability that a photon emitted in voxel `j` reaches any sensor |
| `pde` | probability that a photon that reaches a sensor is detected |
| `lambda(j)` | number of photons emitted in voxel `j` |
| `n(j) = pde * S(j) * lambda(j)` | number of photons emitted in voxel `j` and detected by any sensor |

The weight is the product of a geometric factor, the solid angle (as a fraction of 4 pi) under which the voxel sees the
sensor through the holes of the mask, and of an exponential attenuation in liquid argon.

The measured `h(s)` are treated as Poisson variables with expected value

```text
E(s) = sum_j pde * w(j,s) * lambda(j) = sum_j w(j,s) / S(j) * n(j)
```

The algorithm looks for the maximum likelihood estimate of `n(j)`. The ratio `w(j,s) / S(j)` is the probability that a
photon from voxel `j` that is detected is detected by sensor `s`: it does not depend on `pde`, which is needed only at the end.

The starting point is a uniform distribution, `n(j) = 1`. Then each iteration does the following:

```text
1. expectation:    E(s) = sum_j  w(j,s) / S(j) * n(j)
2. maximization:   M(j) = sum_s  w(j,s) / S(j) * h(s) / E(s)
3. update:         n(j) = n(j) * M(j)
```

1. `expectation` projects the current estimate onto the sensors, to get the expected image.
2. `maximization` projects the ratio between the measured and the expected image back onto the voxels. The result is the
   correction factor of each voxel: above 1 if the data ask for more photons than the current estimate, below 1 if fewer.
3. The current estimate is multiplied by the correction factor.

Each iteration increases the likelihood, or leaves it unchanged, and never gives negative values. From the first iteration
on, the sum of `n(j)` is equal to the total number of measured photons, not counting those in sensors that no voxel can
reach (`E(s) = 0`).

After the last iteration, the output is the number of emitted photons:

```text
photon_amplitudes(j) = lambda(j) = n(j) / (S(j) * pde)
```

Two special cases:

- Cameras without an image in the slice are skipped in both steps. They measured no photons, so they would add nothing to
  `M(j)`. They still count in `S(j)`, which is calculated once from the weights of all the cameras.
- Voxels that no camera can see (`S(j) = 0`), including those outside the fiducial volume, are 0 in the output.

Reference: Y. Vardi, L.A. Shepp and L. Kaufman, "A statistical model for positron emission tomography", J. Am. Stat.
Assoc. 80 (1985) 8, doi:10.2307/2288030.

## Weights

The weights (system matrix) are computed by `mask_weights_computation`. They depend only on the geometry, the voxel size
and the parameters of that process, so they are computed once and reused. The HDF5 file has one dataset per camera:

- 32-bit floats, or 16-bit integers (see below), of shape `(x, y, z, sensor)`, in this order: the sensors of a voxel are
  contiguous in memory. **The kernels rely on this order.**
- a string attribute `camera_id` with the id of the camera in the geometry. The file must contain all the cameras, with
  ids from 0 to the number of cameras minus 1.

They are loaded once per job, when the process is configured. The job stops if the shape of the weights does not match
the geometry, `voxel_size` and the number of sensors. Only the shape and the type are checked, so be careful with weights
made for another camera layout or with other parameters.

While loading, the manager also computes, from the weights:

- the inverse of the sensitivity `1 / S(j)`, summed over all the cameras (0 where `S(j) = 0`)
- with 32-bit weights, a factor for each voxel and camera (`row_scale`): 0 for the voxels that the camera does not see at
  all, which the kernels skip, and 1 for the others

### 16-bit weights

The kernels spend most of the time reading the weights from the GPU memory. With 16-bit integers their size is halved. There
are two ways to get them, which give the same file:

- to compute new weights, set `"weights_type" : "uint16"` in the configuration of `mask_weights_computation`. The default is
  `"float32"`.
- to convert an existing file, without computing the weights again, use a script that needs only Python, `h5py` and `numpy`.
  The original file is not modified, and can still be used:

```bash
python3 tools/data/quantize_mask_weights.py voxel_weights_15mm.h5 voxel_weights_15mm_uint16.h5
```

Nothing changes in the configuration of `volumereco`, except for the name of the file: the type of the weights is read from
the file.

The datasets are the same as with 32-bit weights, but contain unsigned 16-bit integers. For each camera there is also a
dataset `row_scale/<camera>` of 32-bit floats with shape `(x, y, z)`, so that

```text
w(j,s) = integer(j,s) * row_scale(j)
```

The largest weight of each voxel is stored as 65535, therefore the rounding error on a weight is less than 1e-5 of the largest
weight that the same voxel has in the same camera. The sensitivity `S(j)` is computed from the rounded weights, so the number of
photons is still conserved.

## Kernels

The sources are in `src/data/grain/volumereco_cl_manager/cl_src`. For each iteration, in order:

| Kernel | Runs once per | What it does |
| ------ | ------ | ------ |
| `multiply_matrices` | device | Computes `n(j) / S(j)`, so that it is not repeated for each weight |
| `expectation` | camera | Partial sums of `E(s)`. Each work-group sums a block of 512 consecutive voxels (256 with 16-bit weights), each work-item handles 4 sensors. |
| `expectation_sum` | camera | Adds the blocks together and stores `h(s) / E(s)`, or 0 where `E(s)` is 0. |
| `maximization` | camera | Adds the contribution of the camera to `M(j)`. 64 work-items share the sensors of each voxel; a work-group handles 4 voxels. |
| `add_matrices_in_place` | additional device | Adds the `M(j)` of the other devices to that of the first one. |
| `multiply_matrices_in_place` | device | Updates `n(j)`. Also used after the last iteration for the final conversion. |

`invert_matrix` runs only once, when the weights are loaded.

`expectation` and `maximization` take most of the time, because they read the whole matrix at each iteration. They are
arranged to read it in memory order: keep this in mind when changing them. They are compiled when the weights are loaded,
because they depend on their type. The sizes above are the constants `s_voxels_per_block_float`,
`s_voxels_per_block_uint16`, `s_items_per_voxel` and `s_voxels_per_group` in `volumereco_cl_manager.hpp`; they are tuned
for an NVIDIA H100 and do not affect the format of the weights.

The number of sensors per camera must be a multiple of 4 (checked at startup) and at most 1024.

## Computing resources

Thanks to the OpenCL framework, this process can run on both CPUs and GPUs. Nevertheless, a GPU is mandatory for a
full-scale reconstruction; the CPU is enough for tests with large voxels, such as the 150 mm ones of `tests/framework`.

If multiple GPUs are available, the cameras are distributed evenly among them (`camera_id % number of devices`), and so
are the weights.

### Memory

Almost all the memory is taken by the weights: `voxels * sensors * 4 bytes` for each camera, or half of it with 16-bit
weights. The following table shows the total for the full GRAIN geometry (60 cameras with 1024 sensors) as a function of the
voxel size.

| voxel size (mm) | voxels (x, y, z) | 32-bit weights (GB) | 16-bit weights (GB) |
| ------ | ------ | ------ | ------ |
|   10     |   48 x 120 x 134   |    190    |    95     |
|   12     |   40 x 100 x 112   |    110    |    55     |
|   14     |   34 x 86 x 96     |    69     |    35     |
|   15     |   32 x 80 x 90     |    57     |    28     |
|   16     |   30 x 75 x 84     |    46     |    23     |
|   18     |   27 x 67 x 75     |    33     |    17     |
|   20     |   24 x 60 x 67     |    24     |    12     |

These values are calculated (1 GB = 10^9 bytes). The size for one camera is printed when the weights are loaded: with 15 mm
voxels, `Will allocate 900 MB for each system_matrix buffer`, or 450 MB with 16-bit weights.

Loading the weights also takes host memory: as an estimate, the total size of the weights plus about 10 GB for the rest of
the job. With 15 mm voxels this is about 70 GB, or 40 GB with 16-bit weights.

### Time

Average reconstruction time on an NVIDIA H100 80GB, with 60 cameras, 15 mm voxels and 200 iterations, setup excluded:

| weights | average time per event (s) | measured with |
| ------ | ------ | ------ |
| 32-bit | 7.3 | Release build, `info` log level |
| 16-bit | 4.1 | Release build, `info` log level |

The averages do not include the first events of the job, which take longer: the very first one took 14 s with 32-bit weights
and 8 s with 16-bit weights.

The setup is done once per job and mostly consists in loading the weights: about 3 min with 32-bit weights, between 0.5 and
2.5 min with 16-bit weights. It is better to process many events in each job, so that it is not repeated.

## Known limitations

- With more than one device, a slice is reconstructed correctly only if at least one of its images belongs to the first
  device. The output is read from there, but the starting distribution is written only to the devices that have an image.

## Tests

- `tests/framework/170_grain_volumereco.json`: this process only. It reads the images and the weights produced by the
  previous tests.
- `tests/framework/190_grain_full_masks_3mm.json` and `192_grain_full_masks_4mm.json`: full chain, from the optical
  simulation to the reconstruction, with the two camera designs.

They check the size of the voxels, their time ranges, that no amplitude is negative and that the voxels outside the
fiducial volume are 0. They do not check the quality of the reconstruction (yet).
