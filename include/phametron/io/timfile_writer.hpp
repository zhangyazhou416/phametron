#pragma once

// .tim file writing (CLI `-writetim`, out.tim): the FORMAT 1 five-column
// layout the reference engine's writeTim produces (readTimfile.C), so a
// round-tripped file re-reads identically and diffs cleanly.

#include "phametron/model/noise.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// Write the TOA sequence back out as a FORMAT 1 .tim file: header
/// (FORMAT 1, MODE 1 when the fit is weighted, then the T2 noise
/// directives — readTimfile.C writeTim layout), deleted rows carrying the
/// `C` comment prefix, then one 5-column line per TOA with flags appended.
/// TIME/TOFFSET statements cannot occur here — the reader rejects them, so
/// the in-memory TOAs round-trip losslessly.
void write_tim_file(const std::vector<ToaInput>& toas,
                    const std::string& path,
                    bool weighted_fit,
                    const NoiseParameters& noise = {});

} // namespace phametron
