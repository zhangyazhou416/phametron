// JumpSpec parsing — port of TEMPO2 readParfile.C JUMP handling +
// preProcessSimple.C per-TOA matching.

#include "phametron/fit/fitter.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"

#include <algorithm>
#include <cctype>

namespace phametron {

JumpSpec parse_jump_spec(const std::string& rest)
{
    JumpSpec jump;
    jump.condition_text = rest;

    // Tokenize the condition (first three tokens carry MJD/FREQ/NAME/TEL/-flag
    // forms); the value and fit flag are the tokens after them.
    std::vector<std::string> tokens;
    std::string current;
    for (char c : rest) {
        if (std::isspace(static_cast<unsigned char>(c)) != 0) {
            if (!current.empty()) {
                tokens.push_back(current);
                current.clear();
            }
        } else {
            current.push_back(c);
        }
    }
    if (!current.empty()) {
        tokens.push_back(current);
    }
    if (tokens.size() < 2) {
        PHAMETRON_THROW(ParFileError, "JUMP line '{}' too short", rest);
    }

    const std::string kind = normalize_param_name(tokens[0]);
    // TEMPO2: the value lives in token 4 (MJD/FREQ: str4) or token 3
    // (NAME/TEL/-flag: str3); the fit flag is the token after it.
    const auto value_token = [&tokens, &rest](std::size_t index) -> double {
        if (index < tokens.size()) {
            try {
                return std::stod(tokens[index]);
            } catch (const std::invalid_argument&) {
                PHAMETRON_THROW(ParFileError,
                                "JUMP condition '{}' has non-numeric value '{}'",
                                rest,
                                tokens[index]);
            }
        }
        return 0.0;
    };
    // TEMPO2 readParfile.C:295-334: only flag 1 fits — v5 != 1 (including
    // 2) sets fitJump = 0. There is no global-jump flag in the reference.
    const auto fitted_token = [&tokens](std::size_t index) {
        if (index < tokens.size()) {
            return tokens[index] == "1";
        }
        return true; // TEMPO2 defaults fitJump = 1
    };

    if (kind == "MJD") {
        jump.kind = JumpConditionKind::MjdRange;
        if (tokens.size() < 4) {
            PHAMETRON_THROW(ParFileError,
                            "JUMP MJD condition needs '<mjd1> <mjd2> <value> [fit]'");
        }
        jump.bound1 = value_token(1);
        jump.bound2 = value_token(2);
        jump.value = value_token(3);
        jump.fitted = fitted_token(4);
    } else if (kind == "FREQ") {
        jump.kind = JumpConditionKind::FreqRange;
        if (tokens.size() < 4) {
            PHAMETRON_THROW(ParFileError,
                            "JUMP FREQ condition needs '<f1> <f2> <value> [fit]'");
        }
        jump.bound1 = value_token(1);
        jump.bound2 = value_token(2);
        jump.value = value_token(3);
        jump.fitted = fitted_token(4);
    } else if (kind == "NAME" || kind == "TEL") {
        jump.kind =
            kind == "NAME" ? JumpConditionKind::NameMatch : JumpConditionKind::TelMatch;
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError,
                            "JUMP {} condition needs '<{}> <value> [fit]'",
                            kind,
                            kind);
        }
        jump.match_name = tokens[1];
        jump.value = value_token(2);
        jump.fitted = fitted_token(3);
    } else if (kind == "SCALED") {
        // SCALED <flag> <value> [fit]: the -flag value pair supplies the
        // per-TOA jumpScale (preProcessSimple.C SCALED branch).
        jump.kind = JumpConditionKind::Scaled;
        if (tokens.size() < 2) {
            PHAMETRON_THROW(ParFileError, "JUMP SCALED needs a -flag name");
        }
        jump.match_name = tokens[1];
        jump.value = value_token(2);
        jump.fitted = fitted_token(3);
        jump.per_toa_scale = true;
    } else if (tokens[0][0] == '-') {
        jump.kind = JumpConditionKind::FlagMatch;
        jump.match_name = tokens[0]; // includes the leading '-' (flag ID)
        if (tokens.size() >= 2) {
            jump.match_value = tokens[1];
        }
        // TEMPO2: value in str3 (token 2), fit flag in str4 (token 3); the
        // -flag value pair's numeric value becomes the per-TOA jumpScale.
        jump.value = value_token(2);
        jump.fitted = fitted_token(3);
        jump.per_toa_scale = true;
    } else {
        PHAMETRON_THROW(ParFileError,
                        "unrecognized JUMP condition '{}' in '{}'",
                        tokens[0],
                        rest);
    }
    return jump;
}

void match_jumps(const TimingModel& model,
                 const std::vector<ToaInput>& toas,
                 std::vector<ToaCache>& caches)
{
    // TEMPO2 preProcessSimple.C "CHECK JUMPS": every TOA x every JUMP;
    // matches append (index, scale) pairs. Scale is 1.0 except when the
    // condition is a -flag whose value carries the per-TOA scale.
    for (std::size_t i = 0; i < toas.size(); ++i) {
        const ToaInput& input = toas[i];
        ToaCache& cache = caches[i];
        const double sat = static_cast<double>(input.site_arrival_time.days);
        // readTimfile.C:491-492: `.tim JUMP` stores jumpVal in obsn.jump[0]
        // (with obsn.jumpScale[0] left at 0). CHECK JUMPS appends condition
        // matches after this initial entry.
        if (input.tim_jump_index > 0) {
            cache.jump_matches.emplace_back(input.tim_jump_index - 1, 0.0);
        }
        for (std::size_t j = 0; j < model.jumps().size(); ++j) {
            const JumpSpec& jump = model.jumps()[j];
            bool matched = false;
            double scale = 1.0;
            switch (jump.kind) {
            case JumpConditionKind::MjdRange:
                matched = sat >= jump.bound1 && sat < jump.bound2;
                break;
            case JumpConditionKind::FreqRange:
                matched = input.observing_frequency_mhz >= jump.bound1
                          && input.observing_frequency_mhz < jump.bound2;
                break;
            case JumpConditionKind::NameMatch:
                matched = input.source_archive.find(jump.match_name) != std::string::npos;
                break;
            case JumpConditionKind::TelMatch:
                // preProcessSimple.C:291-299: the TEL condition matches TOAs
                // NOT at the given observatory (`strcasecmp(selectedSite,
                // obsSite) != 0 → yes=1`) — the reference's counter-intuitive
                // semantics, replicated verbatim (same as FDJUMP's TEL).
                matched =
                    normalize_param_name(resolve_observatory_alias(input.observatory_id))
                    != normalize_param_name(resolve_observatory_alias(jump.match_name));
                break;
            case JumpConditionKind::FlagMatch:
                for (const ToaFlag& flag : input.flags) {
                    if (("-" + flag.name) == jump.match_name
                        && flag.value == jump.match_value) {
                        matched = true;
                        break;
                    }
                }
                break;
            case JumpConditionKind::Scaled:
                // Only the SCALED condition reads the per-TOA jumpScale from
                // the flag value (preProcessSimple.C:300-306); a plain
                // -flag match keeps scale 1.0.
                for (const ToaFlag& flag : input.flags) {
                    if (("-" + flag.name) == jump.match_name
                        && flag.value == jump.match_value) {
                        matched = true;
                        try {
                            scale = std::stod(flag.value);
                        } catch (const std::invalid_argument&) {
                            scale = 1.0;
                        }
                        break;
                    }
                }
                break;
            }
            if (matched && jump.zero_scale) {
                scale = 0.0;
            }
            if (matched) {
                if (jump.is_sat_jump) {
                    cache.sat_jump_matches.emplace_back(static_cast<int>(j), scale);
                } else {
                    cache.jump_matches.emplace_back(static_cast<int>(j), scale);
                }
            }
        }
    }
}


void generate_fjump(TimingModel& model, const std::vector<ToaInput>& toas)
{
    const std::string& flag_id = model.config().f_jump_flag;
    if (flag_id.empty()) {
        return;
    }
    std::vector<std::string> values;
    for (const ToaInput& toa : toas) {
        if (toa.is_deleted) {
            continue;
        }
        for (const ToaFlag& flag : toa.flags) {
            if (("-" + flag.name) != flag_id) {
                continue;
            }
            if (std::find(values.begin(), values.end(), flag.value) == values.end()) {
                values.push_back(flag.value);
            }
        }
    }
    for (std::size_t l = 1; l < values.size(); ++l) {
        const std::string& val = values[l];
        JumpSpec jump;
        jump.kind = JumpConditionKind::FlagMatch;
        jump.condition_text = flag_id + " " + val + " 0 1";
        jump.match_name = flag_id;
        jump.match_value = val;
        jump.value = 0;
        jump.fitted = true;
        jump.per_toa_scale = false;
        jump.zero_scale = true;
        model.add_jump(std::move(jump));

        FdJumpSpec fd;
        fd.index = 0;
        fd.kind = FdJumpSpec::ConditionKind::FlagMatch;
        fd.condition_tokens = { flag_id, val };
        fd.match_name = flag_id;
        fd.match_value = val;
        fd.value = 0;
        fd.uncertainty = 0;
        fd.fitted = true;
        fd.raw_text = flag_id + " " + val;
        model.fd_jump_state().jumps.push_back(std::move(fd));
    }
}

} // namespace phametron
