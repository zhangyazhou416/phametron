#!/usr/bin/env python3
"""Generate the G6n (GLS / -dcf cholesky) golden dataset.

Deterministic: fixed seed, no wall-clock inputs. Writes into
tests/data/golden/g6_noise/:

  gls.tim        24 '@' TOAs on a 40-day grid, SAT shifted by a red+white
                 noise realization drawn from exactly the covariance the
                 fit will use (CovarianceFunction(covar.dat) + err^2
                 diagonal, cholesky-sampled)
  gls_efac.tim   same TOAs, each line carrying a `-fe 1400` flag
  covar.dat      plain covariance-function file: escaleFactor then C(tau)
                 in s^2 at integer-day lags (exp decay, sigma=1.2us,
                 tau0=12d), 41 lags for the 40-day span

The .par files (gls.par, gls_efac.par) are static text below; the reference
outputs (t2_gls.par, t2_gls_efac.par) must be regenerated with system
tempo2 — the commands are printed at the end.

Note: the prefit residuals of '@' TOAs carry an intrinsic smooth phase
trend (MEAN-reference convention; a zero-injection grid shows the same
trend). Both engines see it identically — the golden pins the FIT behaviour
(bit-exact F0/F1), not the realization scale.
"""

import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data", "golden", "g6_noise")

N = 24
SPAN_DAYS = 40.0
T_START = 55265.0
SIGMA_W_US = 10.0          # white floor (us) — also the .tim error column scale
SIGMA_R = 1.2e-6           # red noise variance scale (s)
TAU0_DAYS = 12.0
SEED = 20261224

PAR = """PSRJ J0000+0000
RAJ 00:00:00.0000        0
DECJ +00:00:00.0000      0
F0  205.93089372975930   1
F1  -4.8737e-16          1
PEPOCH 55264.000000
UNITS TDB
TIMEEPH IF99
CLK TT(BIPM2019)
"""

NOISE_LINES = """T2EFAC -fe 1400 1.5
T2EQUAD -fe 1400 3.0
TNEF -fe 1400 1.2
TNEQ -fe 1400 -6.0
TNGlobalEF 1.1
TNGlobalEQ -7.0
"""


def main():
    os.makedirs(OUT, exist_ok=True)
    random.seed(SEED)

    sats = [T_START + SPAN_DAYS * i / (N - 1) for i in range(N)]
    errs = [SIGMA_W_US * (0.9 + 0.4 * random.random()) for _ in range(N)]

    ndays = math.ceil(sats[-1] - sats[0] + 1e-10)
    covar = [1.0] + [(SIGMA_R ** 2) * math.exp(-t / TAU0_DAYS) for t in range(ndays + 1)]
    with open(os.path.join(OUT, "covar.dat"), "w") as f:
        f.write("\n".join("%.17g" % v for v in covar) + "\n")

    def interp(tau):
        t1 = int(math.floor(tau))
        t = tau - t1
        return covar[1 + t1] * (1 - t) + covar[1 + t1 + 1] * t

    e = [er * 1e-6 for er in errs]
    c = [[interp(abs(sats[i] - sats[j])) for j in range(N)] for i in range(N)]
    for i in range(N):
        c[i][i] += e[i] * e[i]

    lower = [[0.0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1):
            s = c[i][j]
            for k in range(j):
                s -= lower[i][k] * lower[j][k]
            lower[i][j] = math.sqrt(s) if i == j else s / lower[j][j]
    z = [random.gauss(0, 1) for _ in range(N)]
    r = [sum(lower[i][j] * z[j] for j in range(i + 1)) for i in range(N)]

    def toa_lines(flags):
        lines = ["FORMAT 1"]
        for i, (s, er) in enumerate(zip(sats, errs)):
            sat = s - r[i] / 86400.0  # inject time residual r (s) via SAT shift
            line = "fake%02d.rf 1400.000 %.17f %.2f @" % (i, sat, er)
            if flags:
                line += " -fe 1400"
            lines.append(line)
        return "\n".join(lines) + "\n"

    with open(os.path.join(OUT, "gls.tim"), "w") as f:
        f.write(toa_lines(flags=False))
    with open(os.path.join(OUT, "gls_efac.tim"), "w") as f:
        f.write(toa_lines(flags=True))
    # Sort-regression variant: the same TOAs in reverse order. The reference
    # engine sorts obsn once before a cholesky fit (sortToAs) — but its
    # psr_toaidx bookkeeping keeps pre-sort indices, so its own -dcf run on
    # an unsorted file CRASHES (tempo2 >= this snapshot). Phametron sorts
    # first and must reproduce t2_gls.par from this file.
    with open(os.path.join(OUT, "gls_shuffled.tim"), "w") as f:
        f.write("FORMAT 1\n")
        for l in reversed(toa_lines(flags=False).splitlines()[1:]):
            f.write(l + "\n")
    with open(os.path.join(OUT, "gls.par"), "w") as f:
        f.write(PAR)
    with open(os.path.join(OUT, "gls_efac.par"), "w") as f:
        f.write(PAR + NOISE_LINES)

    print("wrote dataset to", OUT)
    print("regenerate the references (needs tempo2 + $TEMPO2 runtime):")
    print(f"  cd {OUT}")
    print(f"  tempo2 -f gls.par gls.tim -dcf covar.dat -outpar t2_gls.par")
    print(f"  tempo2 -f gls_efac.par gls_efac.tim -dcf covar.dat -outpar t2_gls_efac.par")


if __name__ == "__main__":
    main()
