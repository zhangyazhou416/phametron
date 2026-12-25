#pragma once

// .tim (TOA) file reading.
//
// TEMPO2-compatible formats (verified against readTimfile.C and the shipped
// example_data):
//
//   FORMAT 1 (TEMPO2 default; `archive freq SAT err site [flags...]`):
//     fake.rf 1400.000 55264.371234567891 13.48 PKS -f 1400 -fe L-wide
//     ^archive ^freq    ^SAT(MJD)          ^err  ^site  ^-flag value pairs
//
//   FORMAT 2 (site-first; `site freq SAT err [D] [flags...]`):
//     PKS 1400.000 55264.371234567891 13.48 D -f 1400
//     ^PKS ^1403.0 ^55264.37...       ^13.48 ^D=deleted ^flags
//
//   No FORMAT directive: parsed as FORMAT 1 (TEMPO2's detection loop does the
//   same; the fixed-column Parkes/Princeton/ITOA layouts of legacy TEMPO are
//   not supported in M1 — see docs/DEVIATIONS.md).
//
// Comments: lines starting with 'C' or '#' (TEMPO2); leading '!' marks a
// deleted TOA (TEMPO1/psrchive convention — a deliberate superset: TEMPO2
// itself does not honor '!', see docs/DEVIATIONS.md).
//
// Directives: FORMAT n, MODE n implemented; TIME/EPOCH/TRACK/TOFFSET/JUMP/
// SKIP throw TimFileError(NotImplemented) with the line number — they arrive
// with the fit milestones (M4).

#include "phametron/model/toa.hpp"

#include "phametron/model/noise.hpp"

#include <string>
#include <vector>

namespace phametron {

/// TOA-list-level settings read from .tim directives.
struct TimFileHeader {
    std::string source_path;
    int format = 1; ///< FORMAT directive (1 or 2); default 1
    /// MODE directive = TEMPO2 fitMode (readTimfile.C:593-596): 0 unweighted
    /// (default), 1 weighted by the TOA uncertainties. mode_set distinguishes
    /// an explicit directive from the default so it overrides a par MODE.
    int mode = 0;
    bool mode_set = false;
    MJD epoch{}; ///< EPOCH directive reference epoch (legacy directive)
    /// Noise entries read from directives (readTimfile.C shares psr[]'s
    /// pools with the .par ones; GLOBAL_EFAC overwrites the default 1).
    NoiseParameters noise;
};

/// Result of reading one .tim file.
struct TimFile {
    TimFileHeader header;
    std::vector<ToaInput> toas;
};

/// Read a .tim file. Throws phametron::Error:
///   - FileNotFound on open failure
///   - TimFileError on malformed lines / directives (message: file:line)
///   - UnsupportedFormat for unknown FORMAT values or calendar-format SATs
TimFile read_tim_file(const std::string& path);

} // namespace phametron
