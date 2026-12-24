#pragma once

// Phase reference: "zero phase happens when?" — the convention that turns a
// phase model into residuals.
//
// TEMPO2's exact algorithm (formResiduals.C, replicated bit-for-bit here):
//
//   1. phas1 = frac(model_phase(first non-deleted TOA))     [ALWAYS, both
//      policies — it keeps the pre-fold phase small for huge pulse numbers]
//   2. r_i = (P_i - phas1) - nlong(P_i - phas1)             [fold to
//      [-0.5, 0.5] with round-half-away-from-zero]
//   3. REFPHS TZR policy: r_i -= r_tzr — where r_tzr is the folded residual
//      of the synthetic TZR observation at (TZRMJD, TZRSITE, TZRFREQ).
//      NOTE: this shift happens AFTER folding and is NOT re-folded, so TZR
//      residuals live in [-1, 1] cycles, not [-0.5, 0.5]. Replicating this
//      exactly matters at fold boundaries: re-folding after the shift lands
//      individual TOAs on the opposite side of the boundary from TEMPO2
//      (observed live while building golden group G1 — DEVIATIONS #5).
//   4. residual_seconds = r_i / F0   (F0, NOT the instantaneous frequency).
//
// MEAN policy stops after step 2: the first non-deleted TOA has r = 0.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

class TimingModel; // forward

/// Which observation defines zero phase.
enum class ReferencePolicy {
    Mean, ///< first non-deleted TOA (TEMPO2 default, REFPHS MEAN)
    Tzr,  ///< synthetic TOA at TZRMJD (TEMPO2 REFSUB/REFPHS TZR)
};

/// Parse the REFPHS par keyword ("MEAN" | "TZR", case-insensitive).
/// Throws phametron::Error(ParFileError) on any other value.
ReferencePolicy parse_reference_policy(const std::string& text, int line_number);

/// Round half away from zero — TEMPO2's fortran_nlong. Kept bit-exact:
/// this decides which cycle the residual folds into at half-cycle boundaries.
long long round_half_away(long_double x);

/// Fold a phase (cycles) into [-0.5, 0.5] by subtracting the nearest integer
/// cycle — TEMPO2's per-observation fold (algorithm step 2).
long_double fold_phase_cycles(long_double phase_cycles);

/// Fractional part with fmod semantics (sign follows the argument):
/// frac(x) = x - trunc(x). TEMPO2's fortran_mod(phase, 1.0) for phas1.
long_double fractional_part_cycles(long_double phase_cycles);

/// Fill `caches[i].residual_cycles` for the whole sequence using the exact
/// TEMPO2 algorithm described in the file header. Assumes the spin phase
/// (P_i, caches[i].model_phase_cycles) is already computed.
/// @param tzr_phase_cycles model phase at the synthetic TZR observation —
///        computed by the pipeline (which owns the ephemeris/clock context);
///        only consulted when `policy` is Tzr
/// @param model for the phas1 selection range: when START/FINISH are set
///        (raw fit flag 1 = SAT, 2 = BAT), phas1 is taken from the FIRST
///        in-range TOA rather than the global first (TEMPO2 formResiduals.C
///        ~line 2171: the phas1 scan applies the same range filter as the
///        fit — changing it shifts the fold reference by whole pulses)
/// Throws InvalidState when every TOA is deleted (phas1 undefined).
void form_residuals_cycles(ReferencePolicy               policy,
                           long_double                   tzr_phase_cycles,
                           const TimingModel&            model,
                           const std::vector<ToaInput>&  toas,
                           std::vector<ToaCache>&        caches);

/// Parameter descriptors owned here: TZRMJD, TZRFRQ, TZRSITE, REFPHS.
/// Registered into the global registry by parameter_registry().
void register_phase_reference_descriptors(ParameterRegistry& registry);

} // namespace phametron
