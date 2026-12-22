#pragma once

// Phase reference: "zero phase happens when?" — the convention that turns a
// phase model into residuals.
//
// TEMPO2 offers two policies (readParfile.C, formResiduals.C):
//
//   MEAN (default)  — residuals are relative to the first non-deleted
//                     observation: that observation's residual is ~0 cycles.
//                     Implemented as: subtract frac(phase(first obs)) from
//                     every phase, then fold to the nearest integer.
//
//   TZR             — a synthetic observation at (TZRMJD, TZRFREQ, TZRSITE)
//                     is appended to the TOA list; its model phase defines
//                     zero. Implemented in TEMPO2 as: append TZR obs, compute
//                     all residuals (first-obs referenced), then subtract the
//                     TZR obs's residual from every residual — net effect:
//                     residual(t) = [phase(t) - phase(TZRMJD)] folded.
//
// TEMPO2 folds residuals to the nearest integer cycle (fortran_nlong:
// round-half-away-from-zero), keeping them in [-0.5, 0.5] cycles, then
// converts to seconds by dividing by F0 (NOT the instantaneous frequency).
// Phametron replicates both conventions exactly — see ResidualConventions.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <string>

namespace phametron {

class TimingModel; // forward

/// Which observation defines zero phase.
enum class ReferencePolicy {
    Mean, ///< first non-deleted TOA (TEMPO2 default, REFPHS MEAN)
    Tzr,  ///< synthetic TOA at TZRMJD (TEMPO2 REFSUB... REFPHS TZR)
};

/// Parse the REFPHS par keyword ("MEAN" | "TZR", case-insensitive).
/// Throws phametron::Error(ParFileError) on any other value.
ReferencePolicy parse_reference_policy(const std::string& text, int line_number);

/// Round half away from zero — TEMPO2's fortran_nlong. Kept bit-exact:
/// this decides which cycle the residual folds into at half-cycle boundaries.
long long round_half_away(long_double x);

/// Fold a phase (cycles) into [-0.5, 0.5] by subtracting the nearest integer
/// cycle — TEMPO2's residual convention (formResiduals.C line ~2214).
long_double fold_phase_cycles(long_double phase_cycles);

/// Resolve the reference phase (cycles) for a TOA sequence under `policy`.
///  - Tzr:  model phase evaluated at a synthetic TOA (TZRMJD, TZRSITE,
///          TZRFREQ) — throws ParFileError if TZRMJD is not set.
///  - Mean: fractional part of the first non-deleted TOA's model phase.
///          Throws InvalidState when every TOA is deleted.
long_double reference_phase_cycles(const TimingModel&         model,
                                   ReferencePolicy            policy,
                                   const std::vector<ToaInput>& toas,
                                   const std::vector<ToaCache>& caches);

/// Parameter descriptors owned here: TZRMJD, TZRFRQ, TZRSITE, REFPHS.
/// Registered into the global registry by parameter_registry().
void register_phase_reference_descriptors(ParameterRegistry& registry);

} // namespace phametron
