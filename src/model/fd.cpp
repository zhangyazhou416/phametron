// Frequency-dependent delay family (FDDC/FDDI, FD1..FD12, FDJUMP) —
// see model/fd.hpp. Every formula is a verbatim port of the reference
// (readParfile.C:342-462, formResiduals.C:766-799, t2fit_dmother.C:36-44,
// t2fit_stdFitFuncs.C:374-397).

#include "phametron/model/fd.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <sstream>

namespace phametron {

namespace {

// kMaxFdTerms comes from fd.hpp (the reference's param_fd.aSize = 9).

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

std::vector<std::string> split_whitespace(const std::string& text)
{
    std::vector<std::string> tokens;
    std::istringstream stream(text);
    std::string token;
    while (stream >> token) {
        tokens.push_back(token);
    }
    return tokens;
}

/// sscanf("%d") semantics: parse a leading optional-sign integer prefix.
/// Returns false when no digit was consumed (leaving `value` at 0).
bool parse_leading_int(const std::string& text, int& value)
{
    std::size_t i = 0;
    while (i < text.size() && std::isspace(static_cast<unsigned char>(text[i])) != 0) {
        ++i;
    }
    bool negative = false;
    if (i < text.size() && (text[i] == '+' || text[i] == '-')) {
        negative = text[i] == '-';
        ++i;
    }
    const std::size_t digits_start = i;
    long parsed = 0;
    while (i < text.size() && std::isdigit(static_cast<unsigned char>(text[i])) != 0) {
        parsed = parsed * 10 + (text[i] - '0');
        ++i;
    }
    if (i == digits_start) {
        return false;
    }
    value = static_cast<int>(negative ? -parsed : parsed);
    return true;
}

/// sscanf("%lf") semantics: parse a leading floating-point prefix.
bool parse_leading_double(const std::string& text, double& value)
{
    const char* start = text.c_str();
    char* end = nullptr;
    const double parsed = std::strtod(start, &end);
    if (end == start) {
        return false;
    }
    value = parsed;
    return true;
}

/// Numeric .par parameter applier shared by FDDC/FDDI/FD1..FD12.
void apply_numeric_parameter(TimingModel& model, const ParsedParLine& line)
{
    ParameterValue value;
    value.name = normalize_param_name(line.name);
    value.value = parse_number_strict(line.value_text, value.name + " value");
    value.is_set = true;
    value.is_fitted = line.fit_flag == 1;
    value.is_global_fit = line.fit_flag == 2;
    model.set_parameter(std::move(value));
}

ParameterDescriptor
numeric_descriptor(std::string name, std::string units, std::string description)
{
    ParameterDescriptor descriptor;
    descriptor.name = std::move(name);
    descriptor.units = std::move(units);
    descriptor.description = std::move(description);
    descriptor.apply = &apply_numeric_parameter;
    return descriptor;
}

} // namespace

// ---------------------------------------------------------------------------
// Parameter descriptors
// ---------------------------------------------------------------------------

void register_fd_descriptors(ParameterRegistry& registry)
{
    registry.add(numeric_descriptor("FDDC",
                                    "s",
                                    "Frequency-dependent delay amplitude "
                                    "(FDDC / freq_MHz^FDDI)"));
    registry.add(numeric_descriptor("FDDI",
                                    "",
                                    "Frequency-dependent delay exponent "
                                    "(not fittable in TEMPO2)"));
    for (int k = 1; k <= kMaxFdTerms; ++k) {
        registry.add(numeric_descriptor("FD" + std::to_string(k),
                                        "s",
                                        "Frequency-dependent delay term "
                                            + std::to_string(k) + " (ln(freqSSB/1 GHz)^"
                                            + std::to_string(k) + ")"));
    }
}

// ---------------------------------------------------------------------------
// .par line parsing (readParfile.C:342-462)
// ---------------------------------------------------------------------------

bool apply_fd_line(const std::string& upper_name,
                   const std::string& raw_line,
                   TimingModel& model)
{
    // FDDC/FDDI sit before the FD-prefix branch in readParfile.C and are
    // ordinary registry parameters.
    if (upper_name == "FDDC" || upper_name == "FDDI") {
        return false;
    }
    if (upper_name.rfind("FD", 0) != 0) {
        return false;
    }

    // Exact FD<digits>: readParfile.C's sscanf(str+2,"%d%n") + terminator
    // check. The reference accepts fval < param_f.aSize (13), but its
    // param_fd array holds 9 slots — FD10+ write past it (upstream latent
    // bug) while the phase/column loops only ever read FD1..FD9. FD1..FD9
    // are registry parameters here; FD10+ are warned and ignored.
    if (upper_name.size() > 2 && all_digits(upper_name.substr(2))) {
        int fval = 0;
        parse_leading_int(upper_name.substr(2), fval);
        if (fval >= 1 && fval <= kMaxFdTerms) {
            return false; // registry descriptor handles FD1..FD9
        }
        if (fval == 0) {
            PHAMETRON_THROW(ParFileError, "FD0 is not a valid parameter (FD1..FD9)");
        }
        PHAMETRON_LOG_WARN("io.parfile",
                           "FD{} ignored: TEMPO2's phase/column loops read "
                           "FD1..FD{} only (its parse gate accepts up to FD12 "
                           "but stores them past the end of a 9-slot array)",
                           fval,
                           kMaxFdTerms);
        return true;
    }

    const std::vector<std::string> tokens = split_whitespace(raw_line);
    FdJumpState& state = model.fd_jump_state();

    // FDJUMP_SCALE / FDJUMPLOG: prefix matches (strncasecmp with 12 / 9
    // characters in readParfile.C:370/383), value on the same line.
    if (upper_name.rfind("FDJUMP_SCALE", 0) == 0) {
        if (tokens.size() < 2) {
            PHAMETRON_THROW(ParFileError,
                            "FDJUMP_SCALE needs LINEAR or LOG (in '{}')",
                            raw_line);
        }
        // LINEAR -> 0; anything else (LOG or unknown) -> 1.
        state.log_scale = normalize_param_name(tokens[1]) != "LINEAR";
        return true;
    }
    if (upper_name.rfind("FDJUMPLOG", 0) == 0) {
        if (tokens.size() < 2) {
            PHAMETRON_THROW(ParFileError, "FDJUMPLOG needs Y or N (in '{}')", raw_line);
        }
        state.pint_format = true;
        // N -> 0; anything else -> 1.
        state.log_scale = normalize_param_name(tokens[1]) != "N";
        return true;
    }

    // Index extraction (readParfile.C:402-415): FDJUMPDM is idx = -2 (checked
    // before FDJUMP), FDJUMP<n> parses the digits after "FDJUMP", FD<n>JUMP
    // parses after "FD" and switches to the PINT output format.
    int idx = 0;
    if (upper_name.rfind("FDJUMPDM", 0) == 0) {
        idx = -2;
    } else if (upper_name.rfind("FDJUMP", 0) == 0) {
        parse_leading_int(upper_name.substr(6), idx);
    } else {
        parse_leading_int(upper_name.substr(2), idx);
        state.pint_format = true;
    }
    if (idx == 0) {
        // idx == 0: the reference consumes nothing (the line is silently
        // dropped).
        PHAMETRON_LOG_DEBUG("io.parfile",
                            "ignoring FDJUMP line '{}' (index 0)",
                            raw_line);
        return true;
    }

    FdJumpSpec spec;
    spec.index = idx;
    spec.raw_text = raw_line;
    if (tokens.size() < 2) {
        PHAMETRON_THROW(ParFileError,
                        "FDJUMP{} needs a condition (in '{}')",
                        idx,
                        raw_line);
    }

    const std::string condition = normalize_param_name(tokens[1]);
    if (condition == "MJD" || condition == "FREQ") {
        if (tokens.size() < 4) {
            PHAMETRON_THROW(ParFileError,
                            "FDJUMP{} {} needs '<low> <high> <value> [fit]' "
                            "(in '{}')",
                            idx,
                            condition,
                            raw_line);
        }
        spec.kind = condition == "MJD" ? FdJumpSpec::ConditionKind::MjdRange
                                       : FdJumpSpec::ConditionKind::FreqRange;
        spec.condition_tokens = { tokens[1], tokens[2], tokens[3] };
        if (!parse_leading_double(tokens[2], spec.bound1)
            || !parse_leading_double(tokens[3], spec.bound2)) {
            PHAMETRON_THROW(ParFileError,
                            "FDJUMP{} {} bounds are not numeric (in '{}')",
                            idx,
                            condition,
                            raw_line);
        }
        // readParfile.C:430-445: nread>3 sets the value from str4 and the fit
        // flag from str5 (absent -> 0); nread<=3 leaves value 0 and fit 1.
        if (tokens.size() >= 5) {
            if (!parse_leading_double(tokens[4], spec.value)) {
                PHAMETRON_THROW(ParFileError,
                                "FDJUMP{} {} value is not numeric (in '{}')",
                                idx,
                                condition,
                                raw_line);
            }
            spec.fitted = false;
            int flag = 0;
            if (tokens.size() >= 6 && parse_leading_int(tokens[5], flag)) {
                spec.fitted = flag == 1;
            }
        }
    } else if (condition == "NAME" || condition == "TEL"
               || (tokens[1].size() > 0 && tokens[1][0] == '-')) {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError,
                            "FDJUMP{} {} needs '<match> <value> [fit]' "
                            "(in '{}')",
                            idx,
                            condition,
                            raw_line);
        }
        if (condition == "NAME") {
            spec.kind = FdJumpSpec::ConditionKind::NameMatch;
            spec.match_name = tokens[2];
        } else if (condition == "TEL") {
            spec.kind = FdJumpSpec::ConditionKind::TelMatch;
            spec.match_name = tokens[2];
        } else {
            spec.kind = FdJumpSpec::ConditionKind::FlagMatch;
            spec.match_name = tokens[1];
            spec.match_value = tokens[2];
        }
        spec.condition_tokens = { tokens[1], tokens[2] };
        // readParfile.C:447-458: nread>2 sets the value from str3 and the fit
        // flag from str4 (absent -> 0); nread<=2 leaves value 0 and fit 1.
        if (tokens.size() >= 4) {
            if (!parse_leading_double(tokens[3], spec.value)) {
                PHAMETRON_THROW(ParFileError,
                                "FDJUMP{} {} value is not numeric (in '{}')",
                                idx,
                                condition,
                                raw_line);
            }
            spec.fitted = false;
            int flag = 0;
            if (tokens.size() >= 5 && parse_leading_int(tokens[4], flag)) {
                spec.fitted = flag == 1;
            }
        }
    } else {
        // Unrecognized condition: the reference keeps the entry with value 0
        // and fit 1; it never matches any TOA (and is refused at fit time).
        spec.condition_tokens = { tokens[1] };
    }

    state.jumps.push_back(std::move(spec));
    return true;
}

// ---------------------------------------------------------------------------
// Per-TOA matching (preProcessSimple.C:326-375)
// ---------------------------------------------------------------------------

void match_fdjumps(const TimingModel& model,
                   const std::vector<ToaInput>& toas,
                   std::vector<ToaCache>& caches)
{
    const FdJumpState& state = model.fd_jump_state();
    for (std::size_t i = 0; i < toas.size(); ++i) {
        ToaCache& cache = caches[i];
        cache.fdjump_matches.clear();
        if (state.jumps.empty()) {
            continue;
        }
        const ToaInput& input = toas[i];
        const double sat = static_cast<double>(input.site_arrival_time.days);
        // readTimfile.C:495: `.tim JUMP` also seeds obsn.fdjump[0] with the
        // same counter (checked against 1..nfdJumps in the residual loop).
        if (input.tim_jump_index > 0
            && static_cast<std::size_t>(input.tim_jump_index - 1) < state.jumps.size()) {
            cache.fdjump_matches.push_back(input.tim_jump_index - 1);
        }
        for (std::size_t j = 0; j < state.jumps.size(); ++j) {
            const FdJumpSpec& spec = state.jumps[j];
            bool matched = false;
            switch (spec.kind) {
            case FdJumpSpec::ConditionKind::MjdRange:
                matched = sat >= spec.bound1 && sat < spec.bound2;
                break;
            case FdJumpSpec::ConditionKind::FreqRange:
                // condition uses the observing (topocentric) frequency,
                // obsn.freq in the reference (preProcessSimple.C:351).
                matched = input.observing_frequency_mhz >= spec.bound1
                          && input.observing_frequency_mhz < spec.bound2;
                break;
            case FdJumpSpec::ConditionKind::NameMatch:
                matched = input.source_archive.find(spec.match_name) != std::string::npos;
                break;
            case FdJumpSpec::ConditionKind::TelMatch:
                // preProcessSimple.C:359-361: strcasecmp(selected, obs) != 0
                // — TEMPO2's TEL condition matches TOAs NOT at that site
                // (reproduced verbatim).
                matched = normalize_param_name(input.observatory_id)
                          != normalize_param_name(spec.match_name);
                break;
            case FdJumpSpec::ConditionKind::FlagMatch:
                for (const ToaFlag& flag : input.flags) {
                    if (("-" + flag.name) == spec.match_name
                        && flag.value == spec.match_value) {
                        matched = true;
                        break;
                    }
                }
                break;
            case FdJumpSpec::ConditionKind::Unknown:
                break;
            }
            if (matched) {
                cache.fdjump_matches.push_back(static_cast<int>(j));
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Phase contribution (formResiduals.C:766-799)
// ---------------------------------------------------------------------------

long_double FdComponent::phase(const TimingContext& ctx) const
{
    return fd_component_phase(ctx.model, ctx.cache);
}

long_double fd_component_phase(const TimingModel& model, const ToaCache& cache)
{
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const double freq_double = cache.freq_ssb_hz;
    const long_double freq = static_cast<long_double>(freq_double);
    long_double phase = 0.0L;

    // FDDC / FDDI (formResiduals.C:768-773) — long-double arithmetic.
    const ParameterValue* fddc = model.find_parameter("FDDC");
    if (fddc != nullptr && fddc->is_set && freq_double > 1.0) {
        const long_double fddi = model.numeric_or("FDDI", 0.0L);
        phase -= (fddc->value / std::pow(freq * 1.0e-6L, fddi)) * f0;
    }

    // FD1..FD9 (formResiduals.C:774-779, loop bounded by
    // param[param_fd].aSize = 9) — long-double arithmetic.
    for (int k = 0; k < kMaxFdTerms; ++k) {
        const ParameterValue* fd = model.find_parameter("FD" + std::to_string(k + 1));
        if (fd != nullptr && fd->is_set && freq_double > 1.0) {
            phase -= fd->value
                     * std::pow(std::log(freq / 1.0e9L), static_cast<long_double>(k + 1))
                     * f0;
        }
    }

    // FDJUMPs (formResiduals.C:780-799) — double trig factors, as in the
    // reference (`pow`/`log` on double freqSSB).
    const FdJumpState& state = model.fd_jump_state();
    for (const int jump_index : cache.fdjump_matches) {
        if (jump_index < 0
            || static_cast<std::size_t>(jump_index) >= state.jumps.size()) {
            continue;
        }
        const FdJumpSpec& spec = state.jumps[static_cast<std::size_t>(jump_index)];
        if (spec.index == -2) {
            // phaseJ -= fdjumpVal * pow(freqSSB/1e6, -2) * F0 / DM_CONST
            const double dm_const = 2.41e-4;
            phase -= ((spec.value * std::pow(freq_double / 1.0e6, -2)) * f0) / dm_const;
        } else if (state.log_scale) {
            // phaseJ -= fdjumpVal * pow(log(freqSSB/1e9), idx) * F0
            const double factor =
                std::pow(std::log(freq_double / 1.0e9), static_cast<double>(spec.index));
            phase -= (spec.value * factor) * f0;
        } else {
            // phaseJ -= fdjumpVal * pow(freqSSB/1e9, idx) * F0
            const double factor =
                std::pow(freq_double / 1.0e9, static_cast<double>(spec.index));
            phase -= (spec.value * factor) * f0;
        }
    }
    return phase;
}

// ---------------------------------------------------------------------------
// Design-matrix columns (t2Fit_dmother.C:36-44, t2Fit_stdFitFuncs.C:374-392)
// ---------------------------------------------------------------------------

double fddc_fit_column(const TimingModel& model, const ToaCache& cache)
{
    // t2FitFunc_fddc: 1 / pow(freqSSB/1e6, (double)fddi.val[0]).
    const double fddi = static_cast<double>(model.numeric_or("FDDI", 0.0L));
    return 1.0 / std::pow(cache.freq_ssb_hz / 1.0e6, fddi);
}

double fd_fit_column(const ToaCache& cache, int k0)
{
    // t2FitFunc_fd: pow(log(freqSSB/1e9), k+1) with k the 0-based element.
    return std::pow(std::log(cache.freq_ssb_hz / 1.0e9), static_cast<double>(k0 + 1));
}

double
fdjump_fit_column(const TimingModel& model, const ToaCache& cache, int jump_index_0based)
{
    const FdJumpState& state = model.fd_jump_state();
    for (const int match : cache.fdjump_matches) {
        if (match != jump_index_0based) {
            continue;
        }
        if (match < 0 || static_cast<std::size_t>(match) >= state.jumps.size()) {
            return 0.0;
        }
        const FdJumpSpec& spec = state.jumps[static_cast<std::size_t>(match)];
        if (spec.index == -2) {
            return std::pow(cache.freq_ssb_hz / 1.0e6, -2) / 2.41e-4;
        }
        if (state.log_scale) {
            return std::pow(std::log(cache.freq_ssb_hz / 1.0e9),
                            static_cast<double>(spec.index));
        }
        return std::pow(cache.freq_ssb_hz / 1.0e9, static_cast<double>(spec.index));
    }
    return 0.0;
}

} // namespace phametron
