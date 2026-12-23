# third_party

Vendored third-party dependencies of Phametron. Everything here is pinned
verbatim or built from a pinned checkout; none of it is modified at runtime.
The rule of thumb: **gold-parity-critical code is vendored verbatim from
TEMPO2; standards code is vendored from an upstream repo; everything else is
an external reference.**

| Library | Layout | Source | Purpose |
|---------|--------|--------|---------|
| [CLI11](#cli11) | vendored (header-only) | github.com/CLIUtils/CLI11 | CLI parsing for `pham` |
| [jpleph](#jpleph) | vendored (verbatim from TEMPO2) | TEMPO2 `third_party/jpleph` | JPL DE binary ephemeris reader |
| [SOFA](#sofa) | vendored | github.com/handong1979/orbitdynamics | IAU SOFA (C): celestial-to-terrestrial chain |
| [spdlog](#spdlog) | vendored (compiled) | github.com/gabime/spdlog | Structured logging (phasotron-style) |
| [PGPLOT](#pgplot) | **external reference** | github.com/astronomy-software-hub/pgplot | Residual plotting (C11 rewrite) |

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

## PGPLOT (external reference — not vendored here)

The graphics backend is the **C11 rewrite of PGPLOT 5.2.2** from the
[astronomy-software-hub/pgplot](https://github.com/astronomy-software-hub/pgplot)
repository. Its checkout lives inside the sister project's tree at
`../phasar/third_party/pgplot` (the same dependency phasar builds against),
so Phametron **references it in place** — no copy — and both projects build
from one checkout:

```
phametron/CMakeLists.txt  ->  include(cmake/VendoredPGPLOT.cmake)
cmake/VendoredPGPLOT.cmake
    PHAMETRON_PGPLOT_DIR (default ../phasar/third_party/pgplot)
    -> packs the Hershey font via pgpack
    -> generates pgplot_config.h (driver probes: PS always; PNG/X11/SDL if found)
    -> builds OBJECT library phametron_pgplot_objs
src/plot/plot.cpp  ->  links the objects into phametron_plot
```

If the checkout is missing, configure warns and `--plot` degrades to an
error message — the rest of Phametron builds unaffected.

- Upstream: <https://github.com/astronomy-software-hub/pgplot>
- Local checkout: `../phasar/third_party/pgplot` (VERSION, `include/pgplot`,
  `src/`, `data/rgb.txt`)
- License: the rewrite's own terms (see that tree's README); API-compatible
  with classic PGPLOT 5.2.2

Usage example:

```bash
build/debug/apps/pham -f par tim -n --plot /tmp/resid.ps/cps --plot-kind time
```
