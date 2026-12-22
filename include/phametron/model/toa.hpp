#pragma once

// TOA data model: input (observer-provided, immutable) vs cache (derived,
// rebuildable). This is the TEMPO2 `observation` struct split in two —
// TEMPO2 keeps ~100 mixed fields per observation (inputs, ephemeris cache,
// per-planet Shapiro delays, TempoNest signals...); Phametron separates them
// so caches can be dropped and recomputed without touching the inputs.
//
// docs/DESIGN.md §7.2 for the rationale.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

#include <string>
#include <vector>

namespace phametron {

/// One `-name value` pair from a .tim file line (e.g. "-f 1369.000 -fe L-wide").
struct ToaFlag {
    std::string name;   // includes the leading '-'? No: name is stored WITHOUT
                        // the leading '-', e.g. "f"; value as written.
    std::string value;
};

/// A single TOA as provided by the observer. Contains no derived quantities.
struct ToaInput {
    Mjd        site_arrival_time{};       ///< SAT as written in the .tim file (UTC clock reading)
    double     observing_frequency_mhz = 0; ///< Observation centre frequency (MHz)
    double     toa_uncertainty_us     = 0; ///< TOA error bar (microseconds)
    std::string observatory_id;            ///< Observatory code, e.g. "PKS"; "@" = barycentre
    std::string source_archive;           ///< archive/profile file name (FORMAT 1 col 1)
    std::vector<ToaFlag> flags;            ///< -flag value pairs, order preserved
    std::string source_file;              ///< .tim file this line came from (error reporting)
    int        source_line = 0;           ///< 1-based line number in that file
    bool       is_deleted = false;        ///< '!' prefix (TEMPO1 convention) or FORMAT 2 'D'
};

/// Derived quantities for one TOA, filled by pipeline stages in order.
/// Any stage may be re-run by clearing the relevant fields; the whole cache
/// is discardable state — no stage may write into ToaInput.
struct ToaCache {
    // --- barycentric_time stage (M2 for real sites; '@' TOAs are direct) ----
    Mjd barycentric_arrival_time{};       ///< BAT (TDB scale, TEMPO2's `bat`)
    bool barycentric_time_ready = false;  ///< set by the stage that filled it

    // --- spin_phase stage ----------------------------------------------------
    long_double model_phase_cycles = 0;   ///< model phase at BAT, cycles since PEPOCH

    // --- residual_formation stage ---------------------------------------------
    long_double residual_cycles = 0;      ///< folded to [-0.5, 0.5] — TEMPO2 convention
    Seconds     residual{0};              ///< residual_cycles / F0, in seconds

    // --- trace log (only when tracing enabled; see docs/DESIGN.md §15.1) -----
    struct TraceEntry {
        std::string stage;     ///< stage name, e.g. "clock_corrections"
        std::string label;     ///< human-readable one-liner including units
    };
    std::vector<TraceEntry> trace;
};

/// Append a trace entry. Callers only invoke this when tracing is enabled
/// (the pipeline guards it), so the hot path pays nothing for trace strings.
inline void trace_add(ToaCache& cache, std::string stage, std::string label) {
    cache.trace.push_back({std::move(stage), std::move(label)});
}

} // namespace phametron
