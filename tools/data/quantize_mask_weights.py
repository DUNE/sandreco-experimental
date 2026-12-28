"""Convert the GRAIN mask weights from 32-bit floats to 16-bit integers.

The input is a file written by mask_weights_computation: it is only read, never modified. The output is a new HDF5
file with the same datasets, in the same order (x, y, z, sensor), and half the size:
 - /<camera>: unsigned 16-bit integers, with the same attributes as in the input file
 - /row_scale/<camera>: a 32-bit float for each voxel (x, y, z)
so that weight = integer * row_scale. The largest weight of each voxel is stored as 65535, so the error on a weight is
less than 1e-5 of the largest weight that the same voxel has in the same camera.

mask_weights_computation can also write this format directly, with "weights_type" : "uint16" in its configuration:
keep the two aligned.
"""
import argparse
import os
import shutil
import sys
import time

import h5py
import numpy as np

MAX_CODE = 65535


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', help='HDF5 file with the 32-bit weights (it is not modified)')
    parser.add_argument('output', help='HDF5 file to create (it must not exist)')
    return parser.parse_args()


def quantize(weights):
    """Return the 16-bit integers, the scale of each row and the largest error, relative to the maximum of its row."""
    row_max = weights.max(axis=-1)
    if not np.isfinite(row_max).all() or weights.min() < 0:  # a NaN in a row is also its maximum
        raise ValueError('the weights must be finite and not negative')
    scale = row_max / np.float32(MAX_CODE)
    # Rows without weights have a null scale, so that volumereco skips them. The same if they are too small for a float.
    scale[scale < np.finfo(np.float32).tiny] = 0
    inverse = np.divide(np.float32(1), scale, out=np.zeros_like(scale), where=scale > 0)
    codes = weights * inverse[..., np.newaxis]
    exact = codes.copy()
    np.rint(codes, out=codes)
    np.minimum(codes, MAX_CODE, out=codes)
    error = np.abs(np.subtract(exact, codes, out=exact), out=exact).max() / MAX_CODE
    return codes.astype(np.uint16), scale, error


def convert(source, destination):
    cameras = [name for name, item in source.items() if isinstance(item, h5py.Dataset)]
    if not cameras:
        raise ValueError('no datasets found')
    for name in cameras:
        if source[name].dtype != np.float32 or source[name].ndim != 4:
            raise ValueError(f'{name} does not contain 32-bit floats of shape (x, y, z, sensor)')

    start = time.time()
    for n, name in enumerate(cameras, 1):
        weights = source[name]
        codes = destination.create_dataset(name, shape=weights.shape, dtype=np.uint16)
        scales = destination.create_dataset(f'row_scale/{name}', shape=weights.shape[:3], dtype=np.float32)
        for attribute, value in weights.attrs.items():
            # Keep the same type: ufw cannot read a string with another encoding
            codes.attrs.create(attribute, value, dtype=weights.attrs.get_id(attribute).dtype)
        error = 0.
        empty_rows = 0
        for x in range(weights.shape[0]):  # a slice at a time, to use little memory
            codes[x], row_scale, slice_error = quantize(weights[x])
            scales[x] = row_scale
            error = max(error, slice_error)
            empty_rows += np.count_nonzero(row_scale == 0)
        print(f'[{n}/{len(cameras)}] {name}: largest error {error:.1e} of the maximum of the voxel, '
              f'{100 * empty_rows / scales.size:.0f}% voxels without weights, {time.time() - start:.0f} s', flush=True)


def main():
    args = parse_arguments()
    if os.path.exists(args.output):
        sys.exit(f'{args.output} already exists')
    needed = os.path.getsize(args.input) * 0.51
    available = shutil.disk_usage(os.path.dirname(os.path.abspath(args.output))).free
    if available < needed:
        sys.exit(f'Not enough disk space: {needed / 1e9:.1f} GB needed, {available / 1e9:.1f} GB available')

    # The output gets its final name only when it is complete
    temporary = args.output + '.tmp'
    try:
        with h5py.File(args.input, 'r') as source, h5py.File(temporary, 'w') as destination:
            convert(source, destination)
    except ValueError as error:
        os.remove(temporary)
        sys.exit(f'{args.input}: {error}')
    os.rename(temporary, args.output)
    print(f'{args.output}: {os.path.getsize(args.output) / 1e9:.1f} GB '
          f'(it was {os.path.getsize(args.input) / 1e9:.1f} GB)')


if __name__ == '__main__':
    main()
