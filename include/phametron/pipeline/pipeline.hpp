#pragma once

// Residual pipeline — explicit, timed, traceable stages.
//
// TEMPO2's formBatsAll→formResiduals chain is two 2500-line functions whose
// stage order is implicit (and load-bearing: clock corrections must precede
// ephemeris lookup, which must precede Roemer). Phametron makes the stages
// explicit, each with a name, a timing log and a trace entry per TOA
// (docs/DESIGN.md §9, §15.1).
//
// M1 pipeline (barycentric '@' TOAs only — the astrometric chain is M2):
//   1. barycentric_time    '@'/'bat' TOAs: BAT = SAT as-is; real sites
//                          throw NotImplemented (M2 lands clock+ephemeris+Roemer)
//   2. spin_phase          model phase at each BAT
//   3. residual_formation  reference phase (TZR/MEAN) -> fold -> /F0 seconds
//
// Later milestones insert stages 2..N between 1 and the last one — the stage
// list is the place where the physics chain is readable end to end.

#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// Compute residuals for a whole TOA sequence against a model.
///
/// @param model          timing model (parameters + config)
/// @param toas           input TOAs (must not be empty)
/// @param traced_index   optional 0-based TOA index to trace; -1 = none.
///                       When set, that TOA's cache gets a per-stage trace
///                       log suitable for the `--trace` output.
/// @return caches parallel to `toas`
/// Throws phametron::Error — NotImplemented for real-site TOAs in M1,
/// InvalidState for empty sequences, ParFileError when PEPOCH/TZRMJD missing.
std::vector<ToaCache> compute_residuals(const TimingModel&            model,
                                        const std::vector<ToaInput>&  toas,
                                        long long                     traced_index = -1);

/// Render a traced TOA as the human-readable --trace report (docs/DESIGN.md §15.1):
/// one line per stage with the value and its units.
std::string format_trace(std::size_t                observation_index,
                         const ToaInput&            input,
                         const ToaCache&            cache);

} // namespace phametron
