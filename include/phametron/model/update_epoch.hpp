#pragma once

// TEMPO2 -epoch re-centring (updateEpoch.C / preProcess.C), faithful port.
//
// `pham -epoch centre` (TEMPO2: `-epoch centre`) re-expresses the spin/
// astrometric/dispersion expansions about a new reference epoch so the fit
// parameters stay small and decoupled. The transforms are the exact inverse
// of the Taylor re-expansion, applied to the CURRENT parameter values:
//
//   F0..F3   dt in days (Taylor shift; F2/F3 terms only when F3 is set —
//            TEMPO2 gates the whole F3 block on paramSet[F3])
//   PEPOCH   = new epoch
//   RAJ/DECJ propagate by proper motion over dt in Julian years
//            (TEMPO2 uses /365.25; PMRA2/PMDEC2 get the dt^2/2 term)
//   POSEPOCH = new epoch (value overwritten; is_set left untouched — TEMPO2
//            sets val/prefit but not paramSet)
//   DM/DM1/2 same Taylor shift with dt in Julian years; DMEPOCH = new epoch
//   binary   TEMPO2's binary-update block is dead code (`&& 0 == 1`) — the
//            orbit epoch is NOT re-based; Phametron also does nothing.

#include "phametron/core/time.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <string>

namespace phametron {

/// Resolve the -epoch argument against the TOA list (TEMPO2 updateEpoch_str):
///   "centre"/"center" -> truncated middle SAT of the non-deleted TOAs
///   "left"            -> truncated earliest SAT
///   "right"           -> truncated latest SAT
///   anything else     -> parsed as an explicit MJD (no truncation)
/// START/FINISH filtering (TEMPO2 updateEpoch.C): when the bounds are set
/// (raw fit flag 1 = SAT-based), TOAs outside [start−1e-11, finish+1e-11]
/// days are excluded from the earliest/latest scan. The flag-2 (BAT)
/// variant falls back to the SAT comparison pre-residuals.
MJD resolve_epoch_specification(const TimingModel&           model,
                                const std::vector<ToaInput>& toas,
                                const std::string&           specification);

/// Apply the epoch shift to the model (TEMPO2 updateEpoch()).
void update_epoch(TimingModel& model, MJD new_epoch);

} // namespace phametron
