#pragma once

// Jump specifications from the .par file — TEMPO2's JUMP keyword.
//
// TEMPO2 grammar (readParfile.C): `JUMP <condition...> <value> [fit]` where
// the condition is one of:
//   MJD <mjd1> <mjd2>       — TOAs with SAT in [mjd1, mjd2)
//   FREQ <f1> <f2>          — TOAs with observing freq in [f1, f2) (MHz)
//   NAME <name>             — TOAs whose archive file name contains <name>
//   TEL <tel>               — TOAs at observatory <tel>
//   -<flag> <value>         — TOAs carrying the -flag value pair
//   SCALED ...              — per-TOA scale read from the -flag value
// The value is the jump amplitude in seconds; the trailing [fit] flag
// disables fitting when 0.
//
// Per-TOA scale (jumpScale): TEMPO2 reads a numeric value from the -flag
// value pair when the condition starts with '-'; otherwise 1.0.

#include <string>
#include <vector>

#include "phametron/core/long_double.hpp"

namespace phametron {

/// One PHASE par line (readParfile.C:1681-1688: `PHASE <dir> <mjd>`) — a
/// pulse-numbering offset applied AFTER residual formation: every TOA whose
/// SAT exceeds the anchor TOA's SAT gets residual += dir/F0
/// (formResiduals.C:2349-2356). The anchor is the last TOA before the
/// PHASE MJD (preProcessSimple.C:500-512).
struct PhaseJumpSpec {
    int dir = 0;         ///< phaseJumpDir (whole cycles)
    long_double mjd = 0; ///< phaseJump: anchor MJD as written in the .par
    /// .tim PHASE directive stores the previous TOA index as phaseJumpID
    /// (its SAT decides the offset condition). -1 = par PHASE anchor by mjd.
    int anchor_index = -1;
};

enum class JumpConditionKind {
    MjdRange,
    FreqRange,
    NameMatch,
    TelMatch,
    FlagMatch,
    Scaled,
};

struct JumpSpec {
    JumpConditionKind kind = JumpConditionKind::MjdRange;
    std::string condition_text; ///< raw condition tokens (for error messages)
    double bound1 = 0;          ///< mjd1/f1 (range kinds)
    double bound2 = 0;          ///  mjd2/f2 (range kinds)
    std::string match_name;     ///< name/tel/flag-name
    std::string match_value;    ///< flag value (FlagMatch kind)
    double value = 0;           ///< jump amplitude (seconds)
    bool fitted = true;         ///< fit flag (0 disables)
    bool global = false;        ///< fit flag 2: global jump (-global sessions)
    bool per_toa_scale = false; ///< true when the -flag value supplies jumpScale
    bool is_sat_jump = false;   ///< SATJUMP: applied at the clock-corrections
                                ///< level (TEMPO2 obsn.correctionsTT path)
    bool zero_scale = false;    ///< FJUMP-generated jump: reference leaves
                                ///< obsn.jumpScale at 0 for these entries, so
                                ///< the phase term is 0 and t2FitFunc_jump
                                ///< returns 0 (column refused as all-zero).
};

/// Parse a JUMP line's condition/value/fit tokens (TEMPO2 readParfile.C).
/// @param rest the raw text after the "JUMP" keyword
JumpSpec parse_jump_spec(const std::string& rest);

/// FJUMP generation (preProcessSimple3): for every distinct value of the
/// configured flag (excluding the first value), append a JUMP and an FDJUMP
/// whose condition is `<flag> <value>`, both fitted by default.
void generate_fjump(TimingModel& model, const std::vector<ToaInput>& toas);

} // namespace phametron
