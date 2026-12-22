#pragma once

// .tim (TOA) file reading.
//
// Two formats, TEMPO2-compatible:
//
//   FORMAT 1 (legacy TEMPO, one line per TOA):
//     1403.000 55264.371234567891 13.48 PKS
//     ^freq    ^SAT(MJD)          ^err  ^site
//     optional trailing 'obsfreq' token; leading '!' marks a deleted TOA;
//     everything after '!' at end of line is a comment.
//
//   FORMAT 2 (TEMPO2, richer):
//     site freq SAT err [D] [-flag value ...]
//     ^PKS  ^1403.0 ^55264.37... ^13.48  [D=deleted] [-f 1369.0 ...]
//
// Directives: FORMAT n, MODE n, TIME s, EPOCH mjd, TRACK, TOFFSET, JUMP,
// SKIP/NO SKIP. M1 implements FORMAT/MODE; the TOA-modifying directives
// (TIME/EPOCH/JUMP/TOFFSET/TRACK) throw TimFileError(NotImplemented-style)
// with the offending line number — they arrive with the fit milestones.

#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// TOA-list-level settings read from .tim directives.
struct TimFileHeader {
    std::string source_path;
    int  format   = 1;    ///< FORMAT directive (1 or 2); default TEMPO style
    int  mode     = 1;    ///< MODE 1 = SAT epoch, 2 = EPOCH directive epoch
    Mjd  epoch{};         ///< MODE 2 reference epoch
};

/// Result of reading one .tim file.
struct TimFile {
    TimFileHeader            header;
    std::vector<ToaInput>    toas;
};

/// Read a .tim file. Throws phametron::Error:
///   - FileNotFound on open failure
///   - TimFileError on malformed lines / directives (message: file:line)
///   - UnsupportedFormat for unknown FORMAT values or calendar-format SATs
TimFile read_tim_file(const std::string& path);

} // namespace phametron
