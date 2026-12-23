#!/usr/bin/env python3
"""Compare Phametron's design matrix against TEMPO2's -writeres output.

Usage:
    compare_design.py <t2_design.matrix> <pham_design.matrix>

Phametron: `pham -f par tim --dump-design pham_design.matrix`
TEMPO2:    `tempo2 -f par tim -writeres` (writes design.matrix)

Column ORDER differs: TEMPO2 walks its parameter enum (OM before ECC);
Phametron's dump follows its parameter map order. This tool therefore
requires the .par file to identify the fitted-parameter order of both sides
(TEMPO2: enum order ZERO,F0,F1,<binary in enum order>; Phametron: ZERO plus
the alphabetical parameter map).

Rows are matched BY ORDER (both list non-deleted TOAs in file order).

Exit 0 = every column bit-identical; exit 1 = any difference.
Run with `python3 -I` per repo policy.
"""
import sys


def read_dm(path):
    matrix = {}
    nparams = 0
    with open(path) as handle:
        for line in handle:
            parts = line.split()
            if len(parts) == 4:
                i, j = int(parts[0]), int(parts[1])
                matrix[(i, j)] = float(parts[2])
                nparams = max(nparams, j + 1)
    ndata = max(i for (i, _) in matrix) + 1
    return matrix, ndata, nparams


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    t2_matrix, t2_ndata, t2_nparams = read_dm(argv[1])
    ph_matrix, ph_ndata, ph_nparams = read_dm(argv[2])

    if t2_ndata != ph_ndata or t2_nparams != ph_nparams:
        print(f"FAIL: shape differs: tempo2 {t2_ndata}x{t2_nparams} vs "
              f"pham {ph_ndata}x{ph_nparams}")
        return 1

    # Reorder pham columns into tempo2 order using the known fitted-parameter
    # names supplied by the caller through the par file conventions. The
    # caller passes the TEMPO2 order as the 3rd argument (comma-separated)
    # and the Phametron order as the 4th.
    if len(argv) >= 5:
        t2_names = argv[3].split(",")
        ph_names = argv[4].split(",")
    else:
        t2_names = [str(j) for j in range(t2_nparams)]
        ph_names = [str(j) for j in range(ph_nparams)]

    if sorted(t2_names) != sorted(ph_names):
        print("FAIL: column name sets differ")
        return 1

    worst = 0.0
    worst_name = ""
    for name in t2_names:
        t2_col = t2_names.index(name)
        ph_col = ph_names.index(name)
        for i in range(t2_ndata):
            diff = abs(ph_matrix[(i, ph_col)] - t2_matrix[(i, t2_col)])
            if diff > worst:
                worst, worst_name = diff, name
    print(f"compared {t2_ndata}x{t2_nparams} design matrix: "
          f"worst abs diff = {worst:.3e}" +
          (f" in column {worst_name}" if worst > 0 else " (bit-identical)"))
    return 0 if worst == 0.0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
