#pragma once

// TOA selection / deletion rules — ports of the TEMPO2 pre-process
// selection machinery. All rules only set ToaInput::is_deleted (except
// apply_modify_file, which rewrites flag values).
//
//   -del <file>       readTimfile.C: every SAT MJD listed (one per token)
//                     deletes TOAs within 0.001 days of it
//   -filter <tokens>  preProcessSimple.C "Check filtering": `-flag value`
//                     pairs; a TOA carrying ANY matching flag is deleted
//   -pass <tokens>    preProcessSimple.C "Check filtering for pass": a
//                     TOA is KEPT only if it carries a matching flag
//   -modify <file>    preProcess.C: lines `flag oldValue mjd1 mjd2 newValue`
//                     rewrite the flag value for TOAs in (mjd1, mjd2)
//   -select <file>    preProcess.C useSelectFile: PASS/REJECT MJD|TOAERR|
//                     FREQ ranges and `PASS -flag v1 v2 ...` clauses

#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// -del <file>: mark TOAs within 0.001 days of any listed SAT MJD deleted.
/// Throws FileNotFound when the file cannot be opened (TEMPO2 only warns).
void apply_delete_file(std::vector<ToaInput>& toas, const std::string& path);

/// -filter: delete every TOA matching any `-flag value` pair.
void apply_filter_flags(std::vector<ToaInput>& toas,
                        const std::vector<std::string>& tokens);

/// -pass: delete every TOA that matches none of the `-flag value` pairs.
void apply_pass_flags(std::vector<ToaInput>& toas,
                      const std::vector<std::string>& tokens);

/// -modify <file>: rewrite flag values in `flag value mjd1 mjd2 newValue`
/// lines.
void apply_modify_file(std::vector<ToaInput>& toas, const std::string& path);

/// -select <file>: PASS/REJECT MJD|TOAERR|FREQ ranges and PASS -flag lists.
void apply_select_file(std::vector<ToaInput>& toas, const std::string& path);

} // namespace phametron
