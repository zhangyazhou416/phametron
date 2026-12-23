# PHAMETRON 

A modern C++17 pulsar timing engine — TOA prediction, residual computation, and
timing-model fitting.

[中文](README.zh.md)

- **Scientific baseline follows TEMPO2**: every physical result (residuals, fitted
  parameters) is regression-tested against TEMPO2 as the golden reference.
- **Code structure follows PINT**: component-based timing models, self-describing
  parameter registries, and per-TOA full-chain tracing (`--trace`) — the code is
  the documentation.
- **Engineering conventions shared with [Phasotron](../phasotron)**: spdlog module
  logging, a unified error type, and CMake presets.

## Status

| Milestone | Content | Acceptance |
|-----------|---------|------------|
| M1 ✅ | core (logging/errors/strongly-typed time) + par/tim readers + spin-only residuals + `--trace` | G1 ('@' TOAs): 8/8 bit-exact vs TEMPO2 |
| M2 ✅ | clock-chain graph search + DE440 ephemeris + IF99 time ephemeris TT-TDB + Roemer/Shapiro iteration + solar wind + planet Shapiro | G2 ('coe' site): 8/8 within 6.4 ns |
| M3 ✅ | Binary registry + 8 models (BT/ELL1/DD/DDH/DDGR/DDK/DDS/ELL1H); remaining: BTJ/BTX/MSS/ELL1k/T2 on demand | G4: 7/8 golden ≤ 7.3 ns (DDK cross-term ≤ 18.8 ns) |
| M4a ✅ | Linearised fitter (Householder QR, TEMPO2 fit conventions) + analytic design matrix | G5: F0 to 1.9e-15 rel |
| M5 | Full CLI compatibility, PGPLOT plots, documentation freeze | G7/G8 all green |

## Build

Requires: CMake ≥ 3.18, a C++17 compiler, and the `$TEMPO2` runtime data tree
(clock files, ephemerides — Phametron shares TEMPO2's T2runtime data).

```bash
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug          # 7/7 unit tests
```

Presets: `debug` / `release` / `asan` (ASan+UBSan). Vendored third-party code:
spdlog, CLI11, jpleph (verbatim from TEMPO2), SOFA (from
`github.com/handong1979/orbitdynamics`).

## Usage

```bash
# TEMPO2-compatible syntax:
pham -f pulsar.par observations.tim --resid residuals.dat

# Trace a single TOA through every pipeline stage (the main teaching/debug tool):
pham -f pulsar.par observations.tim --trace 4

# Fine-grained log levels:
pham -f pulsar.par observations.tim --log-level "clock:debug,fit:info"
```

Example trace (TOA #4, 'coe' geocentric site):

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

## Design documents

- [docs/DESIGN.md](docs/DESIGN.md) — architecture: component model, parameter
  registry, pipeline, learning path
- [docs/PARITY.md](docs/PARITY.md) — TEMPO2 functional parity matrix and CLI
  compatibility
- [docs/DEVIATIONS.md](docs/DEVIATIONS.md) — written record of every deliberate
  deviation from TEMPO2
- [tests/golden/README.md](tests/golden/README.md) — golden regression how-to

## Naming

Phametron is a self-consistent candidate name with no known collision in the
current pulsar-timing software ecosystem. It joins **Phase** with **Metron**
(Greek, "measure"), pointing at "phase measurement": the observable of pulsar
timing is the pulse phase of arrival, and what we fit is the phase residual.
The CLI short form is `pham`.
