#!/usr/bin/env python3
"""Dynamic-range / quantization-feasibility analysis of the full-size GRAIN mask weights.

Default input: /var/tmp/grain-weights/weights_15mm_pde10.h5
  60 cameras, each (32, 80, 90, 1024) float32 = 230400 voxels x 1024 sensor pixels,
  produced by sandreco mask_weights_computation (15 mm voxels, pde 1.0,
  15 minivoxels/side, LAr attenuation length 5000 mm).

Two phases:
  A. structural stats (ALL cameras, cheap): sparsity, non-zero range in octaves,
     between-voxel vs within-row vs within-column dynamic range, row-normalized
     shape (the EM consumes w/S[v]), per-camera max (scale constants), per-camera
     total weight sum (camera-relevance proxy).
  B. format simulations (subset of cameras, heavy): bf16, fp16 (raw / per-camera
     power-of-2 scale / per-row power-of-2 scale), int16 (global / per-row),
     int8 (per-row). For each: relative-error percentiles (random sample of
     non-zeros, fixed seed) and exact max, fraction crushed to zero (exact), and error
     injected into the row sums S[v] and column sums that the
     expectation/maximization kernels consume (exact).

Usage:
  python3 analyze_weights.py [path] [--sim-all] [--sim-every N] [--out results.json]
"""
import argparse
import json
import sys
import time

import h5py
import numpy as np

FP16_MIN_NORMAL = 2.0**-14      # 6.104e-5
FP16_MIN_SUBNORMAL = 2.0**-24   # 5.96e-8
FP16_MAX = 65504.0
SCALE_CEILING = 60000.0         # keep power-of-2 scaled values below FP16_MAX


def to_bf16(x):
    """Round float32 -> bfloat16 (round-to-nearest-even) -> float32. Assumes finite input."""
    u = x.view(np.uint32)
    lsb = (u >> 16) & np.uint32(1)
    rounded = u + np.uint32(0x7FFF) + lsb
    return (rounded >> np.uint32(16) << np.uint32(16)).view(np.float32)


def pow2_scale_vec(amax, ceiling):
    """Vectorized: largest power of two s.t. amax * s <= ceiling (per element)."""
    out = np.ones_like(amax, dtype=np.float64)
    m = amax > 0
    out[m] = 2.0 ** np.floor(np.log2(ceiling / amax[m]))
    return out


def structural_stats(cam, W):
    """Phase A: dynamic-range decomposition. W is (n_voxels, n_sensors) float32, no copy."""
    n_vox, n_sens = W.shape
    nonz = W > 0
    wmax = float(W.max())
    wmin = float(W.min())
    if wmin < 0:
        print(f"  WARNING [{cam}]: negative weights present (min {wmin:.3e}); "
              f"production weights must be >= 0", file=sys.stderr)
    wabs_max = float(np.abs(W).max())
    wmin_nz = float(W[nonz].min()) if nonz.any() else np.nan

    Wabs = np.abs(W)
    n_nz = int(nonz.sum())
    S = W.sum(axis=1)          # per-voxel sensitivity (row sums)
    rowmax = Wabs.max(axis=1)

    # within-row dynamic range (max/min of |w| over non-zeros, per voxel)
    pos_w = np.where(nonz, Wabs, np.inf)
    rowmin_nz = pos_w.min(axis=1)
    rows_with_nz = nonz.any(axis=1)
    ok = rows_with_nz & np.isfinite(rowmin_nz) & (rowmin_nz > 0) & (rowmax > 0)
    irr = rowmax[ok] / rowmin_nz[ok]

    # within-column dynamic range (per sensor, across voxels)
    colmin_nz = pos_w.min(axis=0)
    colmax = Wabs.max(axis=0)
    okc = nonz.any(axis=0) & (colmin_nz > 0) & (colmax > 0)
    icr = colmax[okc] / colmin_nz[okc]

    rm = rowmax[rowmax > 0]
    between_oct = float(np.log2(rm.max() / rm.min())) if rm.size > 1 else 0.0

    # row-normalized shape: p = w / S; pmax tells how peaked each row is
    S_safe = np.where(S > 0, S, 1.0)
    pmax = np.where(S > 0, rowmax / S_safe, np.nan)
    pmax = pmax[~np.isnan(pmax)]

    return {
        "cam": cam,
        "n_vox": n_vox, "n_sens": n_sens,
        "zeros_frac": float(nonz.mean()),
        "wmax": wmax,
        "wmin_nz": wmin_nz,
        "total_weight_sum": float(S.sum(dtype=np.float64)),
        "global_oct": float(np.log2(wabs_max / wmin_nz)) if (wmin_nz == wmin_nz and wmin_nz > 0) else None,
        "between_row_oct": between_oct,
        "intra_row_oct_med": float(np.log2(np.median(irr))) if irr.size else None,
        "intra_row_oct_p90": float(np.log2(np.percentile(irr, 90))) if irr.size else None,
        "intra_row_oct_max": float(np.log2(irr.max())) if irr.size else None,
        "intra_col_oct_med": float(np.log2(np.median(icr))) if icr.size else None,
        "intra_col_oct_max": float(np.log2(icr.max())) if icr.size else None,
        "pmax_med": float(np.median(pmax)) if pmax.size else None,
        "pmax_max": float(pmax.max()) if pmax.size else None,
        # exact counts, no gather of the ~1.6e8 non-zeros (nonz restricts to w > 0)
        "fp16_raw_frac_underflow": (float(np.count_nonzero(nonz & (W < FP16_MIN_SUBNORMAL))) / n_nz) if n_nz else 0.0,
        "fp16_raw_frac_subnormal": (float(np.count_nonzero(nonz & (W < FP16_MIN_NORMAL))) / n_nz) if n_nz else 0.0,
        "fp16_camscale": float(2.0 ** np.floor(np.log2(SCALE_CEILING / wabs_max))) if wabs_max > 0 else 1.0,
    }


def quant_report(W, w_hat, S, colsums, nonz, rng, n_sub=4_000_000):
    """Compare dequantized w_hat against original w.

    frac_zeroed and the S/colsum errors are exact (full-matrix reductions),
    as is relerr_max (chunked full-matrix pass, no sort needed). The
    relative-error percentiles are estimated from a random sample of up to
    n_sub non-zero entries: sorting all ~1.6e8 non-zeros per scheme dominates
    the runtime, and sample percentiles over ~8e6 draws agree with the exact
    values to far below the differences between schemes.
    """
    r = {}
    n_nz = int(nonz.sum())
    if n_nz == 0:
        return r
    r["frac_zeroed"] = float(np.count_nonzero((w_hat == 0) & nonz)) / n_nz
    pos = rng.integers(0, W.size, size=min(W.size, 3 * n_sub))
    wv = W.ravel()[pos]
    wq = w_hat.ravel()[pos]
    m = wv > 0
    rel = np.abs(wq[m] - wv[m]) / wv[m]
    r["relerr_med"] = float(np.median(rel))
    r["relerr_p99"] = float(np.percentile(rel, 99))
    # exact max over ALL non-zeros (chunked; a handful of subnormal-tail entries
    # per camera can exceed the fp16 half-ulp and are rarely hit by the sample)
    mx = 0.0
    for i in range(0, W.shape[0], 32768):
        wc, qc, nc = W[i:i + 32768], w_hat[i:i + 32768], nonz[i:i + 32768]
        if nc.any():
            wcv, qcv = wc[nc], qc[nc]
            mx = max(mx, float((np.abs(qcv - wcv) / wcv).max()))
    r["relerr_max"] = mx
    S_hat = w_hat.sum(axis=1)
    rows_ok = S > 0
    if rows_ok.any():
        e = np.abs(S_hat[rows_ok] - S[rows_ok]) / S[rows_ok]
        r["S_relerr_med"] = float(np.median(e))
        r["S_relerr_max"] = float(e.max())
    C = w_hat.sum(axis=0)
    cols_ok = colsums > 0
    if cols_ok.any():
        e = np.abs(C[cols_ok] - colsums[cols_ok]) / colsums[cols_ok]
        r["colsum_relerr_med"] = float(np.median(e))
        r["colsum_relerr_max"] = float(e.max())
    return r


def simulate_formats(cam, W):
    """Phase B: quantization scheme simulations on the real matrix."""
    n_vox = W.shape[0]
    rng = np.random.default_rng(0)  # fixed seed: reproducible error subsampling
    nonz = W > 0
    n_nz = int(nonz.sum())
    Wabs = np.abs(W)
    wabs_max = float(Wabs.max())
    S = W.sum(axis=1)
    colsums = W.sum(axis=0)
    rowmax_abs = Wabs.max(axis=1)

    schemes = {}

    # bf16: no scale, fp32 exponent range
    schemes["bf16"] = quant_report(W, to_bf16(W), S, colsums, nonz, rng)

    # fp16 raw (no scale): expect underflow of the small tail
    schemes["fp16_raw"] = quant_report(W, W.astype(np.float16).astype(np.float32), S, colsums, nonz, rng)

    # fp16 with per-camera power-of-2 scale
    s_cam = float(2.0 ** np.floor(np.log2(SCALE_CEILING / wabs_max))) if wabs_max > 0 else 1.0
    cam_key = f"fp16_camscale(2^{int(np.log2(s_cam))})"
    scaled = (W * np.float32(s_cam)).astype(np.float16).astype(np.float32) / np.float32(s_cam)
    schemes[cam_key] = quant_report(W, scaled, S, colsums, nonz, rng)
    # subnormal fraction under the camera scale (exact: |w|*s < t  <=>  |w| < t/s)
    schemes[cam_key]["frac_subnormal"] = float(np.count_nonzero(nonz & (Wabs < FP16_MIN_NORMAL / s_cam))) / n_nz
    schemes[cam_key]["frac_underflow"] = float(np.count_nonzero(nonz & (Wabs < FP16_MIN_SUBNORMAL / s_cam))) / n_nz

    # fp16 with per-row power-of-2 scale
    prs = pow2_scale_vec(rowmax_abs, SCALE_CEILING).astype(np.float32)
    prs[prs <= 0] = 1.0
    scaled_row = (W * prs[:, None]).astype(np.float16).astype(np.float32) / prs[:, None]
    schemes["fp16_rowscale"] = quant_report(W, scaled_row, S, colsums, nonz, rng)
    # exact: |w| * prs[row] < t  <=>  |w| < t / prs[row]
    thr_n = (FP16_MIN_NORMAL / prs)[:, None]
    thr_u = (FP16_MIN_SUBNORMAL / prs)[:, None]
    schemes["fp16_rowscale"]["frac_subnormal"] = float(np.count_nonzero(nonz & (Wabs < thr_n))) / n_nz
    schemes["fp16_rowscale"]["frac_underflow"] = float(np.count_nonzero(nonz & (Wabs < thr_u))) / n_nz

    # int16 global scale
    a_g = np.float32(wabs_max / 32767.0) if wabs_max > 0 else np.float32(1.0)
    i16g = (np.clip(np.round(W / a_g), -32767, 32767) * a_g).astype(np.float32)
    schemes["int16_global"] = quant_report(W, i16g, S, colsums, nonz, rng)

    # int16 per-row scale
    a_r = np.where(rowmax_abs > 0, rowmax_abs / 32767.0, 1.0).astype(np.float32)
    i16r = (np.clip(np.round(W / a_r[:, None]), -32767, 32767) * a_r[:, None]).astype(np.float32)
    schemes["int16_rowscale"] = quant_report(W, i16r, S, colsums, nonz, rng)

    # int8 per-row scale (reference)
    a_r8 = np.where(rowmax_abs > 0, rowmax_abs / 127.0, 1.0).astype(np.float32)
    i8r = (np.clip(np.round(W / a_r8[:, None]), -127, 127) * a_r8[:, None]).astype(np.float32)
    schemes["int8_rowscale"] = quant_report(W, i8r, S, colsums, nonz, rng)

    return schemes, s_cam


def fmt_struct(r):
    def f(x, spec=".1f"):
        return format(x, spec) if x is not None else "n/a"
    return (f"{r['cam']:<14} zeros={r['zeros_frac']:.3f} glo={f(r['global_oct'])} "
            f"btw={f(r['between_row_oct'])} inrow={f(r['intra_row_oct_med'])}/{f(r['intra_row_oct_p90'])}/"
            f"{f(r['intra_row_oct_max'])} incol={f(r['intra_col_oct_med'])}/{f(r['intra_col_oct_max'])} "
            f"pmax={r['pmax_med']:.1e} f16under={r['fp16_raw_frac_underflow']:.3f} "
            f"f16sub={r['fp16_raw_frac_subnormal']:.3f} camscale=2^{int(np.log2(r['fp16_camscale']))}")


def fmt_scheme(name, d):
    if not d:
        return f"    {name:<28} (no non-zeros)"
    extra = ""
    if "frac_subnormal" in d:
        extra = f" sub={d['frac_subnormal']:.4f} ufl={d['frac_underflow']:.4f}"
    return (f"    {name:<28} rel med={d['relerr_med']:.2e} p99={d['relerr_p99']:.2e} max={d['relerr_max']:.2e} "
            f"zeroed={d['frac_zeroed']:.4f}{extra} "
            f"Serr={d.get('S_relerr_med', float('nan')):.2e}/{d.get('S_relerr_max', float('nan')):.2e} "
            f"col={d.get('colsum_relerr_med', float('nan')):.2e}/{d.get('colsum_relerr_max', float('nan')):.2e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path", nargs="?", default="/var/tmp/grain-weights/weights_15mm_pde10.h5")
    ap.add_argument("--sim-all", action="store_true", help="run format simulations on every camera")
    ap.add_argument("--sim-every", type=int, default=0,
                    help="simulate every N-th camera (default: evenly spaced ~10 cameras)")
    ap.add_argument("--out", default="/var/tmp/grain-weights/analysis_results.json")
    args = ap.parse_args()

    t0 = time.time()
    f = h5py.File(args.path, "r")
    cams = list(f.keys())
    print(f"file: {args.path}")
    print(f"cameras: {len(cams)}")

    if args.sim_all:
        sim_set = set(cams)
    else:
        n_sim = args.sim_every if args.sim_every > 0 else max(1, min(10, len(cams)))
        step = max(1, len(cams) // n_sim)
        sim_set = {cams[i] for i in range(0, len(cams), step)}
    print(f"format simulations on {len(sim_set)} cameras: {sorted(sim_set)}\n")

    all_res = []
    for i, cam in enumerate(cams):
        t1 = time.time()
        arr = f[cam][:]
        W = arr.reshape(-1, arr.shape[-1])
        r = structural_stats(cam, W)
        if cam in sim_set:
            r["schemes"], r["fp16_camscale"] = simulate_formats(cam, W)
        all_res.append(r)
        print(fmt_struct(r), flush=True)
        for name, d in r.get("schemes", {}).items():
            print(fmt_scheme(name, d), flush=True)
        print(f"  [{i+1}/{len(cams)} {time.time()-t1:.1f}s, elapsed {time.time()-t0:.0f}s]", flush=True)
        del W, arr

    print("\n===== AGGREGATE over all cameras =====")
    agg = {}
    for k in ["zeros_frac", "global_oct", "between_row_oct", "intra_row_oct_med", "intra_row_oct_p90",
              "intra_row_oct_max", "intra_col_oct_med", "intra_col_oct_max", "pmax_med", "pmax_max",
              "total_weight_sum", "fp16_raw_frac_underflow", "fp16_raw_frac_subnormal"]:
        vals = [r[k] for r in all_res if r.get(k) is not None]
        if vals:
            agg[k] = {"med": float(np.median(vals)), "min": float(np.min(vals)), "max": float(np.max(vals))}
            print(f"  {k:<28} med={agg[k]['med']:.4g} min={agg[k]['min']:.4g} max={agg[k]['max']:.4g}")

    sim_cams = [r for r in all_res if "schemes" in r]
    if sim_cams:
        print(f"\n===== SCHEMES (median/max over {len(sim_cams)} simulated cameras) =====")
        for sn in sim_cams[0]["schemes"]:
            print(f"  --- {sn} ---")
            for k in ["relerr_med", "relerr_p99", "relerr_max", "frac_zeroed", "frac_subnormal",
                      "frac_underflow", "S_relerr_med", "S_relerr_max", "colsum_relerr_med", "colsum_relerr_max"]:
                vals = [r["schemes"][sn].get(k) for r in sim_cams]
                vals = [v for v in vals if v is not None]
                if vals:
                    print(f"      {k:<22} med={np.median(vals):.3e} max={np.max(vals):.3e}")

    print("\nper-camera fp16 power-of-2 scales:")
    for r in all_res:
        print(f"  {r['cam']:<14} wmax={r['wmax']:.4e} scale=2^{int(np.log2(r['fp16_camscale']))} "
              f"({r['fp16_camscale']:.3g})")

    print("\nper-camera total weight sum (relevance proxy; sorted desc):")
    by_sum = sorted(all_res, key=lambda r: r["total_weight_sum"], reverse=True)
    grand = sum(r["total_weight_sum"] for r in all_res)
    for r in by_sum:
        print(f"  {r['cam']:<14} sum={r['total_weight_sum']:.4e}  share={r['total_weight_sum'] / grand * 100:.2f}%")
    print(f"  total={grand:.4e}  max/min camera sum ratio={by_sum[0]['total_weight_sum'] / by_sum[-1]['total_weight_sum']:.2f}")

    with open(args.out, "w") as fh:
        json.dump({"file": args.path, "cameras": all_res,
                   "aggregate": agg, "elapsed_s": time.time() - t0}, fh, indent=1)
    print(f"\nresults written to {args.out}")
    print(f"total elapsed {time.time()-t0:.0f}s")
    f.close()


if __name__ == "__main__":
    main()
