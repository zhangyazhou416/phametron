# third_party

Vendored third-party dependencies of Phametron. Everything here is pinned
verbatim or built from a pinned checkout; none of it is modified at runtime.
The rule of thumb: **gold-parity-critical code is vendored verbatim from
TEMPO2; everything else is vendored verbatim from an upstream repo. The
build is fully offline — no fetch, no system install.**

| Library | Layout | Source | Purpose |
|---------|--------|--------|---------|
| [CLI11](#cli11) | vendored (header-only) | github.com/CLIUtils/CLI11 | CLI parsing for `pham` |
| [jpleph](#jpleph) | vendored (verbatim from TEMPO2) | TEMPO2 `third_party/jpleph` | JPL DE binary ephemeris reader |
| [SOFA](#sofa) | vendored | github.com/handong1979/orbitdynamics | IAU SOFA (C): celestial-to-terrestrial chain |
| [spdlog](#spdlog) | vendored (compiled) | github.com/gabime/spdlog | Structured logging (phasotron-style) |
| [PGPLOT](#pgplot) | vendored (compiled, offline) | github.com/astronomy-software-hub/pgplot | Residual plotting (C11 rewrite) |

---

## CLI11

Header-only command-line parser for the `pham` front end (CLI11 release
v2.x in `cli11/include`). SYSTEM includes keep its warnings out of our
build; there is no compiled object.

- Upstream: <https://github.com/CLIUtils/CLI11>
- License: BSD-3-Clause (kept in `cli11/LICENSE`)

## jpleph

Project Pluto's JPL planetary/lunar ephemeris reader, copied **verbatim**
from TEMPO2's `third_party/jpleph` (plus the `jpl_int.h` internal header it
expects). Interpolation is bit-checked against TEMPO2 via dlopen probes —
do not touch the numerics; golden parity (docs/DEVIATIONS.md #12) depends
on it.

- Source: TEMPO2 source tree, `third_party/jpleph`
- License: public domain per the Project Pluto release

## SOFA

The IAU Standards of Fundamental Astronomy (C edition), vendored from the
`orbitdynamics` mirror repository. Used by the astrometry module for the
celestial-to-terrestrial transformation of real observatory sites
(`AstrometryComponent`). Compiled as a static library with warnings
silenced; only `t_sofa_c.c` (the test harness) is excluded.

- Upstream mirror: <https://github.com/handong1979/orbitdynamics>
- License: SOFA license (see IAU SOFA terms; free for any purpose with
  attribution)

## spdlog

Structured logging backend behind the `PHAMETRON_LOG_*` / `PHAMETRON_THROW`
macros (src/core/log.cpp). Compiled as a static library from the bundled
sources, matching the phasotron logging conventions: per-module sinks,
`[file:function@line]` prefixes, and `--log-level module:level,...` control.

- Upstream: <https://github.com/gabime/spdlog>
- License: MIT

## PGPLOT

The graphics backend is the **C11 rewrite of PGPLOT 5.2.2**, vendored
verbatim from the
[astronomy-software-hub/pgplot](https://github.com/astronomy-software-hub/pgplot)
repository (v1.1.1) at `pgplot/` — an **offline** build: no network
fetch, no system install. The checkout is a CMake project in its own
right; Phametron consumes it with `add_subdirectory` and links the
static target it defines:

```
phametron/CMakeLists.txt  ->  add_subdirectory(third_party/pgplot pgplot_build EXCLUDE_FROM_ALL)
    (static build: PGPLOT_BUILD_SHARED=OFF, no pgplot tests/examples)
    -> pgplot's own CMake: packs the Hershey font via pgpack,
       generates pgplot_config.h (driver probes: PS always; PNG/X11/SDL if found),
       defines the pgplot_static target
src/plot/CMakeLists.txt  ->  phametron_plot links pgplot_static
```

The build needs only libc (PostScript driver); PNG/X11/SDL drivers are
probed and degrade gracefully, so `--plot` always has at least one
device.

To update the vendored copy, rsync from an upstream checkout excluding
`.git .github .claude .clice build .gitignore` (the `.clice` clangd
index alone is ~61 MB).

- Upstream: <https://github.com/astronomy-software-hub/pgplot>
- Vendored: `pgplot/` (VERSION 1.1.1, `include/pgplot`, `src/`,
  `data/rgb.txt`, full upstream docs/examples/tests)
- License: the rewrite's own terms (see that tree's README); API-compatible
  with classic PGPLOT 5.2.2

Usage example:

```bash
build/debug/apps/pham -f par tim -n --plot /tmp/resid.ps/cps --plot-kind time
```
