#!/usr/bin/env python3
"""Compare phametron residuals against a tempo2 reference file.

Usage:
    compare_residuals.py <tempo2_residuals.dat> <pham_res.dat> [tolerance]

tempo2 `-residuals` layout : sat_offset_days  residual_seconds  toa_error
pham `--resid` layout      : freq  sat_mjd  residual_seconds  toa_error  site

Rows are matched BY ORDER: both files list TOAs in .tim file order (the
golden datasets contain no deleted rows). Acceptance: |diff| < tolerance
seconds, tolerance defaulting to 1e-11 — tempo2 prints only ~10 significant
digits, so bit-level agreement appears as agreement to its printed precision.

Exit 0 = all matched within tolerance; exit 1 = any mismatch/missing.
Run with `python3 -I` (isolated) per repo policy.
"""
import sys


def read_tempo2(path):
    residuals = []
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                residuals.append(float(fields[1]))
    return residuals


def read_pham(path):
    residuals = []
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 3:
                residuals.append(float(fields[2]))
    return residuals


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    tolerance = float(argv[3]) if len(argv) > 3 else 1e-11
    reference = read_tempo2(argv[1])
    candidate = read_pham(argv[2])

    if len(reference) != len(candidate):
        print(f"FAIL: row count differs: tempo2 {len(reference)} vs pham {len(candidate)}")
        return 1

    worst = 0.0
    failures = 0
    for row, (expected, actual) in enumerate(zip(reference, candidate)):
        diff = abs(actual - expected)
        worst = max(worst, diff)
        if diff >= tolerance:
            print(f"FAIL: row {row}: tempo2={expected!r} pham={actual!r} diff={diff:.3e}")
            failures += 1
    print(f"compared {len(reference)} TOAs: {failures} failures, "
          f"worst |diff| = {worst:.3e} s (tolerance {tolerance:.1e})")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
