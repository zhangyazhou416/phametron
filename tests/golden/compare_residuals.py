#!/usr/bin/env python3
"""Compare phametron residuals against a tempo2 reference file.

Usage:
    compare_residuals.py <tempo2_residuals.dat> <pham_res.dat> [tolerance] [--absolute]

tempo2 `-residuals` layout : bat_minus_pepoch  residual_seconds  toa_error
pham `--resid` layout      : freq  sat_mjd  residual_seconds  toa_error  site

Rows are matched BY ORDER: both files list TOAs in .tim file order (the
golden datasets contain no deleted rows).

By default both sequences are ANCHORED to their first row (residual_i -
residual_0) before comparing. This removes two convention-level constants
that are not physics: tempo2\'s -nofit run still fits a DC offset (weighted
mean) and subtracts it, and the REFSUB/TZR vs MEAN choice shifts everything
by one constant. The per-TOA shape is the physics. Use --absolute to compare
unanchored values (meaningful once Phametron replicates the DC fit, M4).

Acceptance: |diff| < tolerance seconds, tolerance defaulting to 1e-11
(G1: barycentric TOAs) or overridden per golden group (G2: 1e-8, see
docs/DEVIATIONS.md #7 — tempo2\'s debug prints resolve only ~1e-8 s of the
TT-TDB chain and the observed per-TOA systematic is <= 6.4e-9 s).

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
    args = [a for a in argv[1:] if a != "--absolute"]
    absolute_mode = "--absolute" in argv[1:]
    tolerance = float(args[2]) if len(args) > 2 else 1e-11
    reference = read_tempo2(args[0])
    candidate = read_pham(args[1])

    if len(reference) != len(candidate):
        print(f"FAIL: row count differs: tempo2 {len(reference)} vs pham {len(candidate)}")
        return 1

    if not absolute_mode:
        reference = [r - reference[0] for r in reference]
        candidate = [r - candidate[0] for r in candidate]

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
