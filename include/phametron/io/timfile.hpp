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
// Directives (readTimfile.C): FORMAT n, MODE n, FORMAT 2 (pham extension),
// TIME, EFAC/EQUAD/EFLOOR/EMAX/EMIN/ESET/SIGMA/FMAX/FMIN, INFO, SKIP/NOSKIP,
// JUMP, PHASE, INCLUDE (recursive), END, PROFILE_DIR, GLOBAL_EFAC, T2EFAC,
// T2EQUAD; legacy fixed-column Parkes/Princeton/ITOA files (no FORMAT) and
// .tpo HEAD/TOAS files are auto-detected as in the reference.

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
    /// `.tim PHASE <dir>` protocol jumps (readTimfile.C:574-580): anchor is
    /// the previous stored TOA (phaseJumpID), resolved at residual time.
    struct TimPhaseJump {
        int dir = 0;
        int anchor_index = -1;
    };
    std::vector<TimPhaseJump> phase_jumps;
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

/// JBO binary BAT-file reader (readJBO_bat.C, selected by the CLI -jbo flag).
TimFile read_jbo_tim_file(const std::string& path);

class TimingModel; // forward

/// Append `.tim PHASE` jumps to a model's phase-jump list (par PHASE entries
/// stay first, matching readParfile/readTimfile order).
void merge_tim_phase_jumps(TimingModel& model, const TimFileHeader& header);

} // namespace phametron
