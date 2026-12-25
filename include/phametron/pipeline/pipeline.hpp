#pragma once

// Residual pipeline — explicit, timed, traceable stages.
//
// TEMPO2's formBatsAll→formResiduals chain is two 2500-line functions whose
// stage order is implicit (and load-bearing). Phametron makes the stages
// explicit; the M2 chain (docs/DESIGN.md §9) mirrors global.C exactly:
//
//   1. clock_corrections    site clock → TT(TAI) via the clock-file graph
//                           ('@'/'bat' TOAs skip it: TEMPO2 clockCorr=0)
//   2. ephemeris_lookup     Earth/Sun state vectors; evaluated at
//                           jd = sat + corrTT + Teph + 2400000.5, so it runs
//                           TWICE (first pass for tt2tdb's Earth velocity,
//                           second pass with the settled Teph) — the explicit
//                           replacement for TEMPO2's two-pass hack
//   3. tt_tdb               correctionTT_Teph / correctionTT_TB (IF99)
//   4. barycentric_time     Roemer + Sun-Shapiro iteration (calculate_bclt
//                           port) then the formBats.C assembly
//   5. spin_phase           model phase at the BAT
//   6. residual_formation   reference (TZR/MEAN) → fold → /F0
//
// Site semantics (TEMPO2 readTimfile.C): '@'/'bat' → clockCorr=0, delayCorr=0
// (BAT = SAT); every other site → clockCorr=1, delayCorr=1 (full chain).
// M2 supports '@' and 'coe' (geocentre — zero observatory position).

#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// Elapsed time of one pipeline stage (for the -tcheck timing table).
struct StageTiming {
    std::string stage;
    double milliseconds = 0.0;
};

/// Compute residuals for a whole TOA sequence against a model.
///
/// @param model          timing model (parameters + config)
/// @param toas           input TOAs (must not be empty)
/// @param ephemeris      solar system ephemeris; required when any TOA needs
///                       the delay chain (non-'@' sites), unused for '@'-only
///                       sequences (may be null there)
/// @param traced_index   optional 0-based TOA index to trace; -1 = none.
/// @param timings        optional output: per-stage elapsed times of this call
///                       (nullptr = no timing collection)
/// @param previous_residuals optional residuals from the previous residual
///                       pass (seconds, parallel to `toas`). Only the GWECC
///                       model reads them (its eccRes uses obsn.residual as
///                       left by the previous formResiduals call — the
///                       prefit vector on the postfit pass); nullptr = zeros.
/// @return caches parallel to `toas`
/// Throws phametron::Error — EphemerisError for missing/unavailable ephemeris,
/// InvalidState for empty sequences, ParFileError when PEPOCH/TZRMJD missing.
std::vector<ToaCache>
compute_residuals(const TimingModel& model,
                  const std::vector<ToaInput>& toas,
                  const Ephemeris* ephemeris,
                  long long traced_index = -1,
                  std::vector<StageTiming>* timings = nullptr,
                  const std::vector<Seconds>* previous_residuals = nullptr);

/// Summary statistics of the residuals of the non-deleted TOAs.
struct ResidualSummary {
    std::size_t count = 0; ///< number of non-deleted TOAs
    double mean_us = 0;    ///< mean residual (us)
    double rms_us = 0;     ///< rms about the mean (us)
};

ResidualSummary summarize_residuals(const std::vector<ToaInput>& toas,
                                    const std::vector<ToaCache>& caches);

/// Render a traced TOA as the human-readable --trace report (docs/DESIGN.md §15.1):
/// one line per stage with the value and its units.
std::string
format_trace(std::size_t observation_index, const ToaInput& input, const ToaCache& cache);

} // namespace phametron
