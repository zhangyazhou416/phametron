// JumpSpec parsing — port of TEMPO2 readParfile.C JUMP handling +
// preProcessSimple.C per-TOA matching.

#include "phametron/model/jump.hpp"
#include "phametron/model/parameter.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cctype>

namespace phametron {

JumpSpec parse_jump_spec(const std::string& rest) {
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
                                rest, tokens[index]);
            }
        }
        return 0.0;
    };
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
        jump.kind = kind == "NAME" ? JumpConditionKind::NameMatch
                                   : JumpConditionKind::TelMatch;
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError,
                            "JUMP {} condition needs '<{}> <value> [fit]'",
                            kind, kind);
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
        jump.match_name = tokens[0];   // includes the leading '-' (flag ID)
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
                        "unrecognized JUMP condition '{}' in '{}'", tokens[0], rest);
    }
    return jump;
}

} // namespace phametron
