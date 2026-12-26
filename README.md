<div align="center">

# PHAMETRON

**phase + metron** (Greek, "measure") — *measuring the pulse phase*.

A modern C++17 pulsar timing engine: residual computation and timing-model
fitting, every number regression-tested against TEMPO2 as the golden
reference.

[中文](README.zh.md)

</div>

---

## Why PHAMETRON

| | |
|---|---|
| 🔬 **Science follows TEMPO2** | Same input → same output, verified by golden regression: residuals bit-exact on barycentric TOAs, fit solutions to machine precision (F0 at 1.9e-15 relative), output files column-identical. |
| 🧩 **Structure follows PINT** | Component-based timing models, self-describing parameter registries, per-TOA full-chain tracing (`--trace`) — the code is the documentation. |

## Build

Requires CMake ≥ 3.18, a C++17 compiler, and the runtime data tree
(`config/` in the source tree: clock files, ephemerides, observatory and EOP
tables). PHAMETRON locates it through `$PHAMETRON`:

```bash
export PHAMETRON=$PWD/config        # build-tree runs
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug          # all unit + golden + plugin + Python tests
```

Presets: `debug` / `release` / `asan` (ASan+UBSan). Vendored third-party code
(offline — no fetch, no system install): spdlog · CLI11 · jpleph (verbatim
from TEMPO2) · SOFA · PGPLOT (C11 rewrite from
[astronomy-software-hub/pgplot](https://github.com/astronomy-software-hub/pgplot)).

## Install

```bash
# Release build + user install (no root needed):
cmake --preset release
cmake --build --preset release -j
cmake --install build/release --prefix ~/.local    # drop --prefix for /usr/local

# System-wide:
cmake --preset release && cmake --build --preset release -j
sudo cmake --install build/release

# Components (optional):
cmake --install build/release --prefix ~/.local --component runtime   # just bin/pham
cmake --install build/release --prefix ~/.local --component dev       # just the headers
```

What lands where (GNUInstallDirs layout):

| Component | Files |
|-----------|-------|
| `runtime` | `<prefix>/bin/pham` — the CLI · `<prefix>/config/` — the runtime data tree |
| `dev` | `<prefix>/include/phametron/` — library headers |

The install also records the data-tree location in your shell startup file,
detected from `$SHELL`:

| Shell | Startup file | Line written |
|-------|--------------|--------------|
| `zsh` | `~/.zshrc` | `export PHAMETRON="<prefix>/config"` |
| `bash` | `~/.bashrc` | `export PHAMETRON="<prefix>/config"` |
| `fish` | `~/.config/fish/config.fish` | `set -gx PHAMETRON "<prefix>/config"` |
| other | `~/.profile` | `export PHAMETRON="<prefix>/config"` |

The lines sit in a delimited block (`# >>> PHAMETRON >>> … # <<< PHAMETRON <<<`)
that is replaced on re-install, so a new prefix updates the existing entry
instead of duplicating it. `PHAMETRON_SKIP_SHELL_ENV=1` opts out; `DESTDIR`
installs (packaging) skip it automatically.

Then smoke-test in a new terminal (or `source` the file):

```bash
pham -v && pham -f pulsar.par observations.tim -n
```

## Usage

Python bindings are available too (`import phametron` — C ABI + ctypes,
see [docs/PYTHON.md](docs/PYTHON.md)):

```python
import phametron
s = phametron.load_session("pulsar.par", "observations.tim")
s.compute_residuals()
print(s.residuals().rms_us)
s.fit()
s.write_par("postfit.par")
```


```bash
# TEMPO2-compatible core:
pham -f pulsar.par observations.tim              # load, fit, report
pham -f pulsar.par observations.tim -n           # -nofit: prefit residuals only
pham -f pulsar.par observations.tim -o new.par   # -outpar: post-fit par + errors

# Diagnostics:
pham -f pulsar.par observations.tim --trace 4                        # one TOA, every stage
pham -f pulsar.par observations.tim --log-level "clock:debug,fit:info"
pham -f pulsar.par observations.tim -n --plot /tmp/r.ps/cps --plot-kind time

# TEMPO2-compatible option wave (docs/PARITY.md §9):
pham -f p.par t.tim -fit F1 -fit DM                 # add parameters to the fit set
pham -f p.par t.tim -set F0 205.93 -set NITS 2      # set values / fit iterations
pham -f p.par t.tim -epoch centre -nojump -norescale
pham -f p.par t.tim -residuals -writetim -newpar    # residuals.dat / out.tim / new.par
pham -f p.par t.tim -clock tt_bipm2019 -clkdir /extra/clocks -ephemeris DE440
pham -f a.par a.tim -f b.par b.tim                  # multiple pulsars in one call
```

Post-fit residuals of the G5 golden dataset, rendered by the `--plot` line above:

<p align="center">
  <img src="docs/assets/resid_time.png" alt="PHAMETRON residual plot (post-fit residuals vs SAT)" width="640">
</p>

## Input files at a glance

PHAMETRON reads the standard TEMPO2 formats — your existing `.par`/`.tim`
work unchanged.

`pulsar.par` — timing model, one parameter per line, trailing `1` = fit flag:

```text
PSRJ J0000+0000
RAJ  00:00:00.0000        0
DECJ +00:00:00.0000       0
F0   205.93089372975930   1     # spin frequency (Hz) — fitted
F1   -4.8737e-16          1     # spin derivative — fitted
PEPOCH 55264.000000
TZRMJD 55264.50000000000
TZRSITE @
TZRFREQ 1400.000000
REFPHS TZR
EPHEM DE440
CLK TT(BIPM2019)
```

`observations.tim` — TOAs, FORMAT 1: archive, freq (MHz), SAT (MJD), error (μs), site:

```text
FORMAT 1
fake0.rf 1400.000 55264.371234567891 13.48 @
fake1.rf 1400.000 55266.427386503121 12.11 @
fake2.rf 1400.000 55269.502174383201 14.02 @
fake3.rf 1400.000 55272.556901284732 11.90 @
```

`@` is the solar-system barycentre (no clock/ephemeris chain); real
observatory codes (`coe`, `pks`, …) run the full correction chain. Binary
models attach with `BINARY BT` / `ELL1` / `DD` / … (13 models supported).

## `--trace` — one TOA, every pipeline stage

The main teaching and debugging tool: a single TOA walked through every
correction, each stage labelled with the quantity it contributes.

```
TOA #4  site=coe  sat=55276.6105273902  freq=1400.000000 MHz  err=13.750000 us
  clock_corrections    UTC(coe) -> UTC -> TAI -> TT(BIPM2019) = 66.1840273328488 s
  tt_tdb               TT-Teph = 0.0016169382939938 s, TT-TDB = 16.2551238046624 s
  barycentric_time     roemer = -499.035941102488 s, shapiro_sun = 9.27544e-05 s,
                       shapiro_planets = 7.29e-09 s, solar_wind = 1.0085e-05 s
  spin_phase           phase = 11742125.824 cycles (dt = 1089132.97 s since PEPOCH)
  residual_formation   r = fold(P - frac(P0)) - fold(P_tzr - frac(P0)); residual = r/F0
  => residual = -0.00242850081708431 s
```

## Testing & regression

```bash
ctest --preset debug              # all unit + golden + plugin + Python tests
```

Numerical acceptance is the golden regression suite (`tests/golden/`): each
group G1–G8 pins one functional domain to TEMPO2 output — spin-only
residuals, the full astrometric chain, binary models, fitting, jumps/DMX,
output files — with per-group reproduction commands and tolerances in
[tests/golden/README.md](tests/golden/README.md). Any mismatch must either
be fixed or be written down in [docs/DEVIATIONS.md](docs/DEVIATIONS.md);
nothing silently drifts.

## Troubleshooting

| Symptom | Cause / fix |
|---------|-------------|
| `PHAMETRON environment path is not set` | The runtime data tree isn't configured. `export PHAMETRON=/path/to/config` (the installer writes this to your shell rc automatically). |
| `ClockFileError` naming a missing interval | The clock files don't cover some TOA's epoch — the error lists the gap and the affected TOA count, unlike TEMPO2's warn-and-continue. |
| `-dcf` errors about a MODEL script | The covariance-function file must be the plain DCF layout (first token = the ignored escale factor, then C(τ) at integer-day lags in s²) — the `covarFunc.dat_<PSR>` files written by tempo2's spectral plugins. MODEL-keyword scripts are not supported yet and error out loudly. |
| `-dcf` fit needs sorted TOAs | The cholesky path sorts the TOA sequence by SAT before fitting (the reference engine's documented requirement); a warning-free fit then matches the sorted-input reference exactly. |
| ASan test hangs, spinning at 100% CPU | Environment, not PHAMETRON: on kernels with high ASLR entropy (`vm.mmap_rnd_bits`), AddressSanitizer's shadow-memory mapping intermittently fails at startup and the process loops in `DEADLYSIGNAL` (observed on 6.18 desktop kernels; reproduced on a clean tree). Re-run, or use `setarch -R` to disable ASLR for the test, or `sysctl -w vm.mmap_rnd_bits=28` (root) permanently. The `debug`/`release` presets are unaffected. |
| Plot fails on a headless machine | Use a file device, e.g. `--plot /tmp/r.ps/cps` or `--plot /tmp/r.png/png` (PostScript needs nothing beyond libc). |

## Documentation

| Document | Content |
|----------|---------|
| [docs/DESIGN.md](docs/DESIGN.md) | Architecture: component model, parameter registry, pipeline, learning path |
| [docs/PARITY.md](docs/PARITY.md) | TEMPO2 functional parity matrix and CLI compatibility (§9 with per-option status) |
| [docs/DEVIATIONS.md](docs/DEVIATIONS.md) | Written record of every deliberate deviation from TEMPO2 |
| [tests/golden/README.md](tests/golden/README.md) | Golden regression how-to (G1–G8 datasets, reproduction commands) |
| [third_party/README.md](third_party/README.md) | Vendored dependencies: provenance, layout, update procedure |

## License

PHAMETRON's own code is [MIT](LICENSE). Vendored third-party code keeps its
own license:

| Component | License |
|-----------|---------|
| PGPLOT C11 rewrite (`third_party/pgplot`) | follows the original PGPLOT license — free for **non-commercial** use |
| SOFA (`third_party/sofa`) | IAU SOFA Software License (embedded in each source file; free use with attribution) |
| jpleph | public domain (Project Pluto release) |
| spdlog | MIT |
| CLI11 | BSD-3-Clause |

A built `pham` binary statically links the vendored PGPLOT and therefore
carries the non-commercial term for that component; the PHAMETRON source
itself is MIT.

## Acknowledgements & citation

If PHAMETRON is useful to your work, please cite it via
[CITATION.cff](CITATION.cff), and acknowledge the foundations it builds on:

- **TEMPO2** — Hobbs, Edwards & Manchester 2006, MNRAS 369, 955; Edwards,
  Hobbs & Manchester 2006, MNRAS 372, 1549. Scientific baseline and runtime
  data (clock files, ephemerides, observatory tables).
- **PINT** — Luo et al. 2021, ApJ 911, 45. The component/registry code
  structure.
- **IAU SOFA** — celestial-to-terrestrial transformations.

## Naming

PHAMETRON is a self-consistent candidate name with no known collision in the
current pulsar-timing software ecosystem. It joins **Phase** with **Metron**
(Greek, "measure"), pointing at "phase measurement": the observable of pulsar
timing is the pulse phase of arrival, and what we fit is the phase residual.
The CLI short form is `pham`.
