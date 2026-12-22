# SOFA (C language, IAU Standards of Fundamental Astronomy)

Vendored from https://github.com/handong1979/orbitdynamics.git (branch
`master`, directory `sofa/`) — the official IAU SOFA C library sources
(232 routines + `sofa.h`/`sofam.h`), per project decision: SOFA always comes
from this repository.

Used by Phametron for the fundamental-astroonomy transforms behind real
observatory sites: polar motion (`iau_pom00`), celestial-to-terrestrial
matrices (`iau_c2t00a/b`), vector helpers (`iau_pxp`, `iau_sxp`, `iau_rxp`,
`iau_cp`, `iau_trxp(v)`). This replaces tempo2's Fortran SOFA copy
(source/tempo2/sofa) — the C and Fortran versions implement the same
algorithms (see docs/DEVIATIONS.md #6 for the parity note).

Copyright: IAU SOFA Center (see sofa_copyr.lis). SOFA license terms apply.
