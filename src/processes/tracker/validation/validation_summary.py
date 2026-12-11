#!/usr/bin/env python3
"""Compare and tabulate the JSON summaries of the module sand::tracker::tracker_validation.

compare A.json B.json [--rtol R] [--atol A]
    Print every value that differs between two summaries (numbers beyond the tolerances, other values when not
    equal) and every key present in one only. Exit status 1 if anything differs, 0 otherwise. With the default
    tolerances (0) two runs of a reproducible job compare equal.

table [--group G] [--fields F] summary.json...
    One Markdown row per summary for the fit group G (default "primary/along"; see the "fit" object of a summary:
    "all", "along", "against", "primary/along", "<species>", "<species>/primary/along", ...). Fields: "core" (fits,
    success, dp/p core mean and sigma in %, core widths of the six pulls, chi2/ndf median; the default) or "qop" (median,
    half width 16-84% and fraction beyond 3 of the q/p pull). Rows in the order of the arguments; a summary without
    the group gives a row of dashes.

The definitions of the numbers are in docs/tracker/validation.md. Standard library only.
"""

import argparse
import json
import math
import sys

PULLS = ["x", "y", "tx", "ty", "qop", "t"]


def flatten(node, prefix=""):
    """Return {path: leaf value} of a JSON tree; list items are addressed by their index."""
    out = {}
    if isinstance(node, dict):
        for key, value in node.items():
            out.update(flatten(value, prefix + "/" + key if prefix else key))
    elif isinstance(node, list):
        for i, value in enumerate(node):
            out.update(flatten(value, "{}[{}]".format(prefix, i)))
    else:
        out[prefix] = node
    return out


def is_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def differs(a, b, rtol, atol):
    """Whether two leaves differ: numbers beyond max(atol, rtol |b|), anything else when not equal."""
    if is_number(a) and is_number(b):
        return abs(a - b) > max(atol, rtol * abs(b))
    return a != b


def compare(args):
    with open(args.a) as f:
        a = flatten(json.load(f))
    with open(args.b) as f:
        b = flatten(json.load(f))
    n = 0
    for key in sorted(set(a) | set(b)):
        if key not in b:
            print("only in A: {} = {}".format(key, a[key]))
            n += 1
        elif key not in a:
            print("only in B: {} = {}".format(key, b[key]))
            n += 1
        elif differs(a[key], b[key], args.rtol, args.atol):
            extra = ""
            if is_number(a[key]) and is_number(b[key]):
                extra = "  (B - A = {:+.6g})".format(b[key] - a[key])
            print("{}: A = {}, B = {}{}".format(key, a[key], b[key], extra))
            n += 1
    print("{} difference(s)".format(n))
    return 1 if n else 0


def fmt(x, spec, scale=1.0):
    """A number in the format spec, '-' for null or NaN."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "-"
    return format(scale * x, spec)


def table(args):
    if args.fields == "core":
        head = ["sample", "fits", "success %", "dp/p core mean %", "dp/p core sigma %"]
        head += ["pull " + p for p in PULLS] + ["chi2/ndf median"]
    else:
        head = ["sample", "fits", "success %", "q/p pull median", "q/p pull half width 16-84%", "q/p pull beyond 3 %"]
    print("| " + " | ".join(head) + " |")
    print("|" + "---|" * len(head))
    for path in args.summaries:
        with open(path) as f:
            s = json.load(f)
        label = s.get("label") or path
        g = s.get("fit", {}).get(args.group)
        if g is None:
            print("| " + " | ".join([label] + ["-"] * (len(head) - 1)) + " |")
            continue
        row = [label, str(g["fits"]), fmt(g["success_rate"], ".1f", 100.0)]
        if args.fields == "core":
            row += [fmt(g["dp_over_p"]["core_mean"], "+.2f", 100.0), fmt(g["dp_over_p"]["core_sigma"], ".2f", 100.0)]
            row += [fmt(g["pulls"][p]["core_sigma"], ".2f") for p in PULLS]
            row += [fmt(g["chi2_ndf_median"], ".3f")]
        else:
            q = g["pulls"]["qop"]
            row += [fmt(q["median"], "+.2f"), fmt(q["half_width_68"], ".2f"), fmt(q["tail_3"], ".0f", 100.0)]
        print("| " + " | ".join(row) + " |")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    c = sub.add_parser("compare", help="differences between two summaries")
    c.add_argument("a")
    c.add_argument("b")
    c.add_argument("--rtol", type=float, default=0.0, help="relative tolerance of numbers (default 0)")
    c.add_argument("--atol", type=float, default=0.0, help="absolute tolerance of numbers (default 0)")
    t = sub.add_parser("table", help="Markdown table of a fit group")
    t.add_argument("summaries", nargs="+")
    t.add_argument("--group", default="primary/along")
    t.add_argument("--fields", choices=["core", "qop"], default="core")
    args = parser.parse_args()
    return compare(args) if args.command == "compare" else table(args)


if __name__ == "__main__":
    sys.exit(main())
