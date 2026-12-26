#pragma once

// .par (pulsar parameter) file reading.
//
// TEMPO2's readParfile.C is 3026 lines of per-parameter strcmp branches that
// fill parallel arrays. Phametron's reader is ~150 lines: tokenize each line,
// look the name up in the ParameterRegistry, let the owning descriptor apply
// it. Unknown parameters are warned about and kept verbatim (they round-trip
// on output), unknown *values* throw ParFileError with file:line.
//
// File format (TEMPO2-compatible):
//   PSRJ J0437-4715              # name line, 'PSR'/'PSRJ'/'NAME' synonyms
//   F0 205.93089372975930 1      # value, optional fit flag (0/1)
//   JUMP T2 -3.0 1               # multi-token params keep extras
//   # comment / blank lines ignored
// Keywords like EPHEM/CLK/UNITS/TIMEEPH/T2C/REFPHS set model configuration.

#include "phametron/model/timing_model.hpp"

#include <map>
#include <string>
#include <utility>

namespace phametron {

/// Read a .par file into a fresh TimingModel.
/// Throws phametron::Error:
///   - FileNotFound when the file cannot be opened (message: path + errno)
///   - ParFileError on unparseable values (message carries file:line)
TimingModel read_par_file(const std::string& path, bool strict_unknown = false);

/// Apply one parsed .par line to the model — the read_par_file line path
/// (JUMP/SIFUNC/ORBIFUNC special cases included). Used by -global merges.
void apply_par_line_to_model(TimingModel& model,
                             const std::string& raw_line,
                             const ParsedParLine& parsed,
                             const std::string& path,
                             int line_number,
                             bool strict_unknown = false);

/// Tokenize a par file into (raw line, parsed) pairs — comments/blanks
/// skipped; the raw text feeds the JUMP condition parser.
/// Throws FileNotFound when the file cannot be opened.
std::vector<std::pair<std::string, ParsedParLine>>
tokenize_par_file(const std::string& path);

/// Write a TimingModel back out in TEMPO2-compatible format (post-fit .par).
/// Parameters that were set print as `NAME VALUE [FIT]`; unknown lines are
/// echoed verbatim at the end. Pure .par files round-trip bit-exactly.
/// @param uncertainties parameter name -> post-fit uncertainty (the 4th
/// outpar column, TEMPO2 format `NAME value fit err`); empty = no err column.
/// @param toas optional TOA list used to resolve PHASE-jump anchors — the
/// reference echoes `PHASE <dir> <anchor SAT + 1 s>` (textOutput.C:1697);
/// without it the lines echo the raw par MJD.
void write_par_file(const TimingModel& model,
                    const std::string& path,
                    const std::map<std::string, double>& uncertainties = {},
                    const std::vector<ToaInput>* toas = nullptr);

} // namespace phametron
