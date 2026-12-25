#pragma once

// Observatory clock correction chains — port of TEMPO2 clkcorr.C
// (the graph-search rewrite) plus its TabulatedFunction helper.
//
// How the chain works (TEMPO2 semantics, replicated exactly):
//
//   1. Index every `$TEMPO2/clock/*.clk` (+ optional extra dir). Each file's
//      first line `# clock_from clock_to [badness]` is a directed edge
//      between clock realizations, weighted by `badness`.
//   2. To correct an observation, run a Dijkstra search from the site's
//      clock name (observatory table) to the target clock (the CLK par
//      keyword, default "TT(TAI)"). Edges whose file does not cover the
//      observation MJD are blocked and the search retried — so different
//      TOAs may take different chains.
//   3. Walk the chain: each step reads its file at
//      `sat + accumulated_correction/86400` (the accumulated correction
//      feeds back into the next file's argument), linearly interpolated
//      between tabulated samples.
//   4. getCorrectionTT = plain double sum of the per-step corrections.
//
// A read-only in-memory index of clock files is process-global state built
// once (docs/DESIGN.md §7.4 — read-only registry, not mutable global state).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

#include <string>
#include <utility>
#include <vector>

namespace phametron {

/// One step of a resolved chain: which file, what it corrected to, its value.
/// Mirrors TEMPO2's observation.correctionsTT[] entries.
struct ClockCorrectionStep {
    double correction;       ///< seconds
    std::string corrects_to; ///< clock realization reached by this step
};

/// The resolved correction chain for one observation.
struct ClockCorrectionResult {
    std::vector<ClockCorrectionStep> steps;
    /// Sum of all step corrections in seconds — TEMPO2 getCorrectionTT
    /// (plain double accumulation, bit-for-bit).
    double total_seconds = 0.0;
};

/// Compute the clock correction chain for one observation.
/// @param clock_from  site clock name (e.g. "UTC(coe)"); empty is an error
/// @param clock_to    target realization (the par CLK keyword, e.g. "TT(TAI)")
/// @param sat_days    SAT (MJD, days) — doubles as the chain validity probe
/// @param site_fallback_utc  when true, an unresolvable `clock_from` falls
///        back to plain "UTC" (TEMPO2's CLK4 approximation path)
/// Throws phametron::Error(ClockFileError) when no chain exists or a file
/// does not cover the observation time.
ClockCorrectionResult compute_clock_corrections(const std::string& clock_from,
                                                const std::string& clock_to,
                                                MJD sat_days,
                                                bool site_fallback_utc = true);

/// Define a custom directed clock-correction chain from clock-file names
/// (TEMPO2 CLK_CORR_CHAIN / defineClockCorrectionSequence): tokens are clock
/// file names (or paths); the chain must be contiguous (each file's
/// clock_to equals the next file's clock_from). Used before automatic
/// Dijkstra routing whenever the requested clock_from/clock_to pair and MJD
/// fall inside the chain's coverage. Matching/validation is deferred until
/// the clock-file index is loaded (so -clkdir paths are present).
void define_clock_correction_sequence(const std::vector<std::string>& tokens);

/// Convenience overload taking the raw rest of a CLK_CORR_CHAIN par line.
void define_clock_correction_sequence(const std::string& file_list);

/// Add an extra clock-file search directory (TEMPO2 -clkdir semantics:
/// files there get badness offset -0 → preferred over $TEMPO2/clock copies).
/// Must be called before the first compute_clock_corrections().
void add_clock_search_path(const std::string& directory);

} // namespace phametron
