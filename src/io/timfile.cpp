// .tim reader — TEMPO2 FORMAT 1/2 + full readTimfile.C directive/format
// grammar (legacy Parkes/Princeton/ITOA and .tpo HEAD/TOAS detection,
// INCLUDE recursion, stateful error/filter directives, PHASE/SKIP/JUMP,
// JBO binary reader). See io/timfile.hpp.

#include "phametron/io/timfile.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

std::vector<std::string> split_whitespace(const std::string& line)
{
    std::vector<std::string> tokens;
    std::istringstream stream(line);
    std::string token;
    while (stream >> token) {
        tokens.push_back(token);
    }
    return tokens;
}

std::string upper_copy(std::string text)
{
    for (char& c : text) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return text;
}

std::string strip_comment_and_deletion(const std::string& line, bool& is_deleted)
{
    is_deleted = false;
    std::size_t start = 0;
    while (start < line.size()
           && std::isspace(static_cast<unsigned char>(line[start])) != 0) {
        ++start;
    }
    if (start < line.size() && line[start] == '!') {
        is_deleted = true;
        ++start;
    }
    std::string_view body(line.data() + start, line.size() - start);
    const std::size_t bang = body.find('!');
    if (bang != std::string_view::npos) {
        body = body.substr(0, bang);
    }
    return std::string(body);
}

MJD parse_tim_sat(const std::string& token, const std::string& path, int line_number)
{
    const MJD parsed = parse_mjd(token, path + ":" + std::to_string(line_number));
    if (parsed.days > 100000.0L) {
        PHAMETRON_THROW(TimFileError,
                        "SAT '{}' at {}:{} looks like a calendar date (yyyymmdd.hh), "
                        "not an MJD — convert to MJD for now (calendar support: M2)",
                        token,
                        path,
                        line_number);
    }
    return parsed;
}

bool looks_like_flag_token(const std::string& token)
{
    return !token.empty() && token[0] == '-'
           && (token.size() == 1
               || std::isdigit(static_cast<unsigned char>(token[1])) == 0);
}

/// C sscanf("%lf")-style prefix parse (at least one numeric character).
bool scan_double_prefix(const std::string& text, double& out)
{
    const char* begin = text.c_str();
    char* end = nullptr;
    const double value = std::strtod(begin, &end);
    if (end == begin) {
        return false;
    }
    out = value;
    return true;
}

bool scan_int_prefix(const std::string& text, int& out)
{
    const char* begin = text.c_str();
    char* end = nullptr;
    const long value = std::strtol(begin, &end, 10);
    if (end == begin) {
        return false;
    }
    out = static_cast<int>(value);
    return true;
}

bool scan_longdouble_prefix(const std::string& text, long_double& out)
{
    const char* begin = text.c_str();
    char* end = nullptr;
    const long double value = std::strtold(begin, &end);
    if (end == begin) {
        return false;
    }
    out = static_cast<long_double>(value);
    return true;
}

std::string safe_substr(const std::string& text, std::size_t pos, std::size_t len)
{
    if (pos >= text.size()) {
        return std::string();
    }
    return text.substr(pos, len);
}

struct ParserShared {
    TimFile* out = nullptr;
    int jump_val = 0;
    int fdjump_val = 0;
    int info_num = -1;
    int depth = 0;
};

struct ParserState {
    double efac = 1.0;
    double equad = 0.0;
    double efloor = -1.0;
    double eset = -1.0;
    double emax = -1.0;
    double emin = -1.0;
    double sigma = 0.0;
    double fmax = -1.0;
    double fmin = -1.0;
    double time = 0.0;
    bool skip = false;
    bool end = false;
    std::string profile_dir;
};

bool is_known_free_directive(const std::string& upper)
{
    static const char* const kNames[] = {
        "END",     "PROFILE_DIR", "GLOBAL_EFAC", "EFAC",   "EQUAD",  "EFLOOR",
        "T2EFAC",  "T2EQUAD",     "EMAX",        "EMIN",   "ESET",   "FMAX",
        "FMIN",    "SIGMA",       "INFO",        "PHASE",  "TIME",   "MODE",
        "INCLUDE", "SKIP",        "JUMP",        "NOSKIP", "FORMAT",
    };
    for (const char* name : kNames) {
        if (upper == name) {
            return true;
        }
    }
    return false;
}

/// Reference valid-TOA block (readTimfile.C:423-533): parse-time EFAC/EQUAD
/// error state, time offset, error filters, flags, SKIP. Returns true when
/// the TOA is stored (dropped/marked-deleted semantics mirror the reference).
bool finalize_toa(ParserState& state, ParserShared& shared, ToaInput& toa)
{
    toa.toa_uncertainty_us =
        std::sqrt(std::pow(toa.toa_uncertainty_us, 2.0) + state.equad * state.equad);
    toa.parse_equad = state.equad;
    if (state.sigma != 0.0) {
        toa.toa_uncertainty_us = state.sigma;
    }
    toa.toa_uncertainty_us *= state.efac;
    toa.parse_efac = state.efac;
    if (state.eset > -1.0) {
        toa.toa_uncertainty_us = state.eset;
    }
    toa.tim_jump_index = shared.jump_val;
    if (state.time != 0.0) {
        toa.site_arrival_time.days +=
            static_cast<long_double>(state.time / 60.0 / 60.0 / 24.0);
    }
    if (state.efloor != -1.0 && toa.toa_uncertainty_us < state.efloor) {
        toa.toa_uncertainty_us = state.efloor;
    }
    if (state.emax != -1.0 && toa.toa_uncertainty_us > state.emax) {
        toa.is_deleted = true;
    }
    if (state.emin != -1.0 && toa.toa_uncertainty_us < state.emin) {
        toa.is_deleted = true;
    }
    bool valid = true;
    if (state.fmax != -1.0 && toa.observing_frequency_mhz > state.fmax) {
        valid = false;
    }
    if (state.fmin != -1.0 && toa.observing_frequency_mhz < state.fmin) {
        valid = false;
    }
    if (shared.info_num != -1) {
        toa.flags.push_back({ "i", std::to_string(shared.info_num) });
    }
    if (state.skip) {
        valid = false;
    }
    toa.parse_orig_error_us = toa.toa_uncertainty_us;
    return valid;
}

void parse_file(const std::string& path, ParserShared& shared);

/// Parse directive lines (shared between Tempo2 free format and legacy
/// formats' non-TOA branch). `tokens` is the line tokenized.
void handle_directive(const std::vector<std::string>& tokens,
                      ParserState& state,
                      ParserShared& shared,
                      const std::string& path)
{
    if (tokens.empty()) {
        return;
    }
    const std::string upper = upper_copy(tokens[0]);
    if (state.skip) {
        // readTimfile.C: while skipping only NOSKIP is honored (the else
        // branch outside `skip==0`).
        if (upper == "NOSKIP") {
            state.skip = false;
        }
        return;
    }
    auto need = [&](std::size_t count) { return tokens.size() >= count; };
    if (upper == "END") {
        state.end = true;
    } else if (upper == "PROFILE_DIR") {
        if (need(2)) {
            state.profile_dir = tokens[1];
        }
    } else if (upper == "GLOBAL_EFAC") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            shared.out->header.noise.t2_global_efac = value;
        }
    } else if (upper == "EFAC") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.efac = value;
        }
    } else if (upper == "EQUAD") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.equad = value;
        }
    } else if (upper == "EFLOOR") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.efloor = value;
        }
    } else if (upper == "EMAX") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.emax = value;
        }
    } else if (upper == "EMIN") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.emin = value;
        }
    } else if (upper == "ESET") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.eset = value;
        }
    } else if (upper == "FMAX") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.fmax = value;
        }
    } else if (upper == "FMIN") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.fmin = value;
        }
    } else if (upper == "SIGMA") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.sigma = value;
        }
    } else if (upper == "INFO") {
        int value = 0;
        if (need(2) && scan_int_prefix(tokens[1], value)) {
            shared.info_num = value;
        }
    } else if (upper == "TIME") {
        double value = 0.0;
        if (need(2) && scan_double_prefix(tokens[1], value)) {
            state.time += value;
        }
    } else if (upper == "T2EFAC" || upper == "T2EQUAD") {
        if (need(4)) {
            NoiseSpec spec;
            spec.flag_id = tokens[1];
            spec.flag_val = tokens[2];
            spec.value = std::strtod(tokens[3].c_str(), nullptr);
            if (upper == "T2EFAC") {
                shared.out->header.noise.t2_efac.push_back(std::move(spec));
            } else {
                shared.out->header.noise.t2_equad.push_back(std::move(spec));
            }
        }
    } else if (upper == "MODE") {
        int value = 0;
        if (need(2) && scan_int_prefix(tokens[1], value)) {
            shared.out->header.mode = value;
            shared.out->header.mode_set = true;
        }
    } else if (upper == "PHASE") {
        int dir = 0;
        if (need(2) && scan_int_prefix(tokens[1], dir)) {
            TimFileHeader::TimPhaseJump jump;
            jump.dir = dir;
            jump.anchor_index = shared.out->toas.empty()
                                    ? -1
                                    : static_cast<int>(shared.out->toas.size()) - 1;
            shared.out->header.phase_jumps.push_back(jump);
        }
    } else if (upper == "INCLUDE") {
        if (need(2) && shared.depth < 64) {
            std::filesystem::path current(path);
            std::filesystem::path target(tokens[1]);
            if (!target.is_absolute()) {
                target = current.parent_path() / target;
            }
            ++shared.depth;
            parse_file(target.string(), shared);
            --shared.depth;
        } else if (!need(2)) {
            PHAMETRON_LOG_WARN("io.timfile", "Unable to parse INCLUDE line in {}", path);
        }
    } else if (upper == "SKIP") {
        state.skip = true;
    } else if (upper == "NOSKIP") {
        state.skip = false;
    } else if (upper == "JUMP") {
        ++shared.jump_val;
    } else if (upper == "FORMAT") {
        // Header line: format was detected before parsing.
    }
}

ToaInput parse_free_format_toa(const std::vector<std::string>& tokens,
                               const std::string& path,
                               int line_number,
                               bool is_deleted,
                               ParserState& state)
{
    ToaInput toa;
    toa.is_deleted = is_deleted;
    toa.source_archive = tokens[0];
    if (!state.profile_dir.empty()) {
        toa.source_archive = state.profile_dir + "/" + toa.source_archive;
    }
    toa.observing_frequency_mhz = std::strtod(tokens[1].c_str(), nullptr);
    toa.site_arrival_time = parse_tim_sat(tokens[2], path, line_number);
    toa.toa_uncertainty_us = std::strtod(tokens[3].c_str(), nullptr);
    toa.observatory_id = tokens[4];
    toa.source_file = path;
    toa.source_line = line_number;

    std::size_t next = 5;
    while (next < tokens.size()) {
        const std::string& raw_flag = tokens[next];
        if (!looks_like_flag_token(raw_flag)) {
            ++next;
            continue;
        }
        std::string flag_name = raw_flag.substr(1);
        ++next;
        std::string flag_value;
        if (next < tokens.size() && !looks_like_flag_token(tokens[next])) {
            flag_value = tokens[next];
            ++next;
        }
        if (flag_name == "addsat") {
            double offset = 0.0;
            if (scan_double_prefix(flag_value, offset)) {
                toa.site_arrival_time.days += static_cast<long_double>(offset) / 86400.0L;
            }
        }
        toa.flags.push_back({ flag_name, flag_value });
    }
    return toa;
}

ToaInput parse_site_first_toa(const std::vector<std::string>& tokens,
                              const std::string& path,
                              int line_number,
                              bool is_deleted)
{
    ToaInput toa;
    toa.is_deleted = is_deleted;
    toa.observatory_id = tokens[0];
    toa.observing_frequency_mhz = std::strtod(tokens[1].c_str(), nullptr);
    toa.site_arrival_time = parse_tim_sat(tokens[2], path, line_number);
    toa.toa_uncertainty_us = std::strtod(tokens[3].c_str(), nullptr);
    toa.source_file = path;
    toa.source_line = line_number;

    std::size_t next = 4;
    if (next < tokens.size() && tokens[next] == "D") {
        toa.is_deleted = true;
        ++next;
    }
    while (next < tokens.size()) {
        const std::string& raw_flag = tokens[next];
        if (!looks_like_flag_token(raw_flag)) {
            ++next;
            continue;
        }
        std::string flag_name = raw_flag.substr(1);
        ++next;
        std::string flag_value;
        if (next < tokens.size() && !looks_like_flag_token(tokens[next])) {
            flag_value = tokens[next];
            ++next;
        }
        if (flag_name == "addsat") {
            double offset = 0.0;
            if (scan_double_prefix(flag_value, offset)) {
                toa.site_arrival_time.days += static_cast<long_double>(offset) / 86400.0L;
            }
        }
        toa.flags.push_back({ flag_name, flag_value });
    }
    return toa;
}

enum class TimFormat {
    Tempo2Free,
    SiteFirst,
    Legacy,
};

/// Legacy fixed-column Parkes / Princeton / ITOA parser (readTimfile.C:343-420).
/// Returns true when a TOA line was recognized and stored; sets `recognized`
/// false for directive/comment lines. `skip_directive` is true when the line
/// was a malformed fixed-column candidate (reference valid==-2) and its
/// directive handling is skipped.
bool parse_legacy_line(const std::string& line,
                       const std::string& path,
                       int line_number,
                       ParserState& state,
                       ParserShared& shared,
                       bool& recognized,
                       bool& skip_directive)
{
    recognized = false;
    skip_directive = false;
    const std::vector<std::string> first_tokens = split_whitespace(line);
    if (first_tokens.empty()) {
        return false;
    }
    if (first_tokens[0] == "C" || first_tokens[0] == "c") {
        return false; // Comment line
    }
    if (upper_copy(first_tokens[0]) == "INCLUDE") {
        return false; // Falls through to directive handling
    }

    ToaInput toa;
    toa.source_file = path;
    toa.source_line = line_number;
    bool is_parkes = false;
    bool is_princeton = false;
    bool is_itoa = false;

    if (!line.empty() && line[0] == ' ') {
        // Parkes format
        recognized = true;
        if (line.size() < 79) {
            skip_directive = true;
            return false;
        }
        is_parkes = true;
    } else if (line.size() >= 2 && line[1] == ' ') {
        is_princeton = true;
        recognized = true;
    } else if (line.size() > 14 && line[14] == '.') {
        is_itoa = true;
        recognized = true;
    } else {
        return false;
    }

    auto fail = [&]() {
        recognized = false;
        skip_directive = true;
        return false;
    };

    if (is_parkes) {
        toa.source_archive = safe_substr(line, 1, 25);
        double freq = 0.0;
        if (!scan_double_prefix(safe_substr(line, 25, 9), freq)) {
            return fail();
        }
        toa.observing_frequency_mhz = freq;
        long_double sat = 0;
        if (scan_longdouble_prefix(safe_substr(line, 34, 21), sat)) {
            toa.site_arrival_time = MJD(sat);
        } else {
            toa.site_arrival_time = MJD(0);
        }
        double phase_offset = 0.0;
        if (!scan_double_prefix(safe_substr(line, 55, 8), phase_offset)) {
            return fail();
        }
        toa.phase_offset_cycles = phase_offset;
        double err = 0.0;
        if (!scan_double_prefix(safe_substr(line, 63, 8), err)) {
            return fail();
        }
        toa.toa_uncertainty_us = err;
        const std::vector<std::string> site_tokens =
            split_whitespace(safe_substr(line, 79, std::string::npos));
        toa.observatory_id =
            site_tokens.empty() ? std::string() : site_tokens[0].substr(0, 1);
    } else if (is_princeton) {
        const std::vector<std::string> site_tokens = split_whitespace(line);
        toa.observatory_id =
            site_tokens.empty() ? std::string() : site_tokens[0].substr(0, 1);
        toa.source_archive = "NOT SET";
        double freq = 0.0;
        if (!scan_double_prefix(safe_substr(line, 15, 9), freq)) {
            return fail();
        }
        toa.observing_frequency_mhz = freq;
        long_double sat = 0;
        if (scan_longdouble_prefix(safe_substr(line, 25, 20), sat)) {
            toa.site_arrival_time = MJD(sat);
        } else {
            toa.site_arrival_time = MJD(0);
        }
        double err = 0.0;
        if (!scan_double_prefix(safe_substr(line, 45, 9), err)) {
            return fail();
        }
        toa.toa_uncertainty_us = err;
        double dmoffset = 0.0;
        if (scan_double_prefix(safe_substr(line, 68, 10), dmoffset)) {
            char buffer[64];
            std::snprintf(buffer, sizeof(buffer), "%.10g", dmoffset);
            toa.flags.push_back({ "dmo", buffer });
        }
    } else {
        // ITOA format
        toa.source_archive = "NOT SET";
        long_double sat = 0;
        if (scan_longdouble_prefix(safe_substr(line, 9, 19), sat)) {
            toa.site_arrival_time = MJD(sat);
        } else {
            toa.site_arrival_time = MJD(0);
        }
        double err = 0.0;
        if (!scan_double_prefix(safe_substr(line, 28, 6), err)) {
            return fail();
        }
        toa.toa_uncertainty_us = err;
        double freq = 0.0;
        if (!scan_double_prefix(safe_substr(line, 34, 11), freq)) {
            return fail();
        }
        toa.observing_frequency_mhz = freq;
        double phase_offset = 0.0;
        if (!scan_double_prefix(safe_substr(line, 45, 10), phase_offset)) {
            return fail();
        }
        toa.phase_offset_cycles = phase_offset;
        const std::vector<std::string> site_tokens =
            split_whitespace(safe_substr(line, 57, std::string::npos));
        toa.observatory_id =
            site_tokens.empty() ? std::string() : site_tokens[0].substr(0, 2);
    }

    if (finalize_toa(state, shared, toa)) {
        shared.out->toas.push_back(std::move(toa));
    }
    return true;
}

void parse_file(const std::string& path, ParserShared& shared)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open tim file '{}' (errno {})",
                        path,
                        errno);
    }
    std::vector<std::string> lines;
    std::string raw;
    while (std::getline(file, raw)) {
        if (!raw.empty() && raw.back() == '\r') {
            raw.pop_back();
        }
        lines.push_back(raw);
    }

    // Format detection: the reference scans whitespace tokens for FORMAT
    // (Tempo2 free format) or HEAD (.tpo header) across the whole file.
    bool saw_format = false;
    bool saw_head = false;
    bool format_two = false;
    int tpo_toas_line = -1;
    for (std::size_t li = 0; li < lines.size(); ++li) {
        const std::vector<std::string> tokens = split_whitespace(lines[li]);
        if (tokens.size() >= 2 && tokens[0] == "FORMAT") {
            saw_format = true;
            if (tokens[1] == "2") {
                format_two = true;
            }
        }
        if (tokens.size() >= 2 && tokens[0] == "HEAD") {
            saw_head = true;
        }
        for (const std::string& token : tokens) {
            if (token == "FORMAT") {
                saw_format = true;
            } else if (token == "HEAD") {
                saw_head = true;
            }
        }
        if (tpo_toas_line < 0 && upper_copy(lines[li]) == "TOAS") {
            tpo_toas_line = static_cast<int>(li);
        }
    }

    TimFormat format = TimFormat::Tempo2Free;
    std::size_t start_line = 0;
    if (saw_format) {
        format = format_two ? TimFormat::SiteFirst : TimFormat::Tempo2Free;
        if (shared.depth == 0 && format_two) {
            shared.out->header.format = 2;
        }
    } else if (saw_head) {
        format = TimFormat::Legacy;
        if (tpo_toas_line >= 0) {
            start_line = static_cast<std::size_t>(tpo_toas_line) + 1;
        } else {
            start_line = lines.size(); // no TOAS section
        }
    } else {
        format = TimFormat::Legacy;
    }

    ParserState state;
    for (std::size_t li = start_line; li < lines.size() && !state.end; ++li) {
        const std::string& original_line = lines[li];
        const int line_number = static_cast<int>(li) + 1;
        if (format == TimFormat::Legacy) {
            bool recognized = false;
            bool skip_directive = false;
            if (parse_legacy_line(original_line,
                                  path,
                                  line_number,
                                  state,
                                  shared,
                                  recognized,
                                  skip_directive)) {
                continue;
            }
            if (!recognized && !skip_directive) {
                handle_directive(split_whitespace(original_line), state, shared, path);
            }
            continue;
        }

        if (format == TimFormat::SiteFirst) {
            const std::vector<std::string> tokens = split_whitespace(original_line);
            if (tokens.empty()) {
                continue;
            }
            const std::string upper = upper_copy(tokens[0]);
            if (is_known_free_directive(upper)) {
                handle_directive(tokens, state, shared, path);
                continue;
            }
            if (tokens.size() >= 4) {
                ToaInput toa = parse_site_first_toa(tokens, path, line_number, false);
                if (finalize_toa(state, shared, toa)) {
                    shared.out->toas.push_back(std::move(toa));
                }
            } else {
                PHAMETRON_LOG_WARN("io.timfile",
                                   "unknown directive '{}' at {}:{} — ignored",
                                   tokens[0],
                                   path,
                                   line_number);
            }
            continue;
        }

        // Tempo2 free format.
        std::string line = original_line;
        while (!line.empty()
               && std::isspace(static_cast<unsigned char>(line.back())) != 0) {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        std::size_t first_char = line.find_first_not_of(" \t");
        if (first_char == std::string::npos) {
            continue;
        }
        if (line[first_char] == '#' || line[first_char] == 'C') {
            continue;
        }
        bool bang_deleted = false;
        std::string body = strip_comment_and_deletion(line, bang_deleted);
        const std::vector<std::string> tokens = split_whitespace(body);
        if (tokens.empty()) {
            continue;
        }
        const std::string upper_first = upper_copy(tokens[0]);

        if (upper_first == "FORMAT") {
            continue; // header line
        }

        bool reference_i_deleted = false;
        std::vector<std::string> toa_tokens = tokens;
        if (tokens[0] == "I" && tokens.size() >= 6) {
            reference_i_deleted = true;
            toa_tokens.assign(tokens.begin() + 1, tokens.end());
        }

        bool looks_like_toa = toa_tokens.size() >= 5;
        if (looks_like_toa) {
            double freq = 0.0;
            double err = 0.0;
            if (!scan_double_prefix(toa_tokens[1], freq)
                || !scan_double_prefix(toa_tokens[3], err)) {
                looks_like_toa = false;
            }
        }
        if (looks_like_toa) {
            ToaInput toa = parse_free_format_toa(toa_tokens,
                                                 path,
                                                 line_number,
                                                 bang_deleted || reference_i_deleted,
                                                 state);
            if (finalize_toa(state, shared, toa)) {
                shared.out->toas.push_back(std::move(toa));
            }
            continue;
        }

        if (is_known_free_directive(upper_first)) {
            handle_directive(tokens, state, shared, path);
        } else if (!state.skip) {
            PHAMETRON_LOG_WARN("io.timfile",
                               "unknown directive '{}' at {}:{} — ignored",
                               tokens[0],
                               path,
                               line_number);
        }
    }
}

// ---------------------------------------------------------------------------
// JBO binary BAT-file reader — port of readJBO_bat.C
// ---------------------------------------------------------------------------

double date_to_mjd(int idat)
{
    int monthd[13] = { 0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 };
    const int iyr = static_cast<int>(idat / 10000) + 1900;
    const int imn = static_cast<int>((idat / 100) % 100);
    const int idy = static_cast<int>(idat % 100);
    double nd = static_cast<double>(static_cast<int>(iyr * 365.25));
    if ((iyr % 4) == 0) {
        monthd[2] = 29;
        nd = nd - 1;
    } else {
        monthd[2] = 28;
    }
    for (int i = 1; i < imn; ++i) {
        nd = nd + monthd[i];
    }
    return static_cast<double>((nd + idy) - 678956);
}

void swap4_bytes(char* raw)
{
    const char a = raw[0];
    const char b = raw[1];
    const char c = raw[2];
    const char d = raw[3];
    raw[0] = d;
    raw[1] = c;
    raw[2] = b;
    raw[3] = a;
}

void swap8_bytes(char* raw)
{
    swap4_bytes(raw);
    swap4_bytes(raw + 4);
    int* i = reinterpret_cast<int*>(raw);
    const int a = i[0];
    const int b = i[1];
    i[1] = a;
    i[0] = b;
}

void make_chars(const char* raw, char cbuf[25][9])
{
    for (int i = 0; i < 25; ++i) {
        std::memcpy(cbuf[i], raw + i * 8, 8);
        cbuf[i][8] = '\0';
    }
}

} // namespace

TimFile read_tim_file(const std::string& path)
{
    TimFile tim;
    tim.header.source_path = path;
    ParserShared shared;
    shared.out = &tim;
    parse_file(path, shared);

    PHAMETRON_LOG_INFO("io.timfile",
                       "loaded {}: {} TOAs (FORMAT {}, MODE {})",
                       path,
                       tim.toas.size(),
                       tim.header.format,
                       tim.header.mode);
    return tim;
}

TimFile read_jbo_tim_file(const std::string& path)
{
    TimFile tim;
    tim.header.source_path = path;
    std::FILE* batfile = std::fopen(path.c_str(), "r");
    if (batfile == nullptr) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open JBO tim file '{}' (errno {})",
                        path,
                        errno);
    }
    int dmyi = 0;
    int itype = 0;
    char raw_record[25 * 8];
    char cbuf[25][9];
    double* doubles = reinterpret_cast<double*>(raw_record);
    char sites[256][25] = {};
    int nsite = 0;
    int record_index = 0;

    while (!std::feof(batfile)) {
        if (std::fread(&dmyi, 1, 4, batfile) != 4) {
            // The reference loop has no feof break and relies on a final
            // sentinel record; stop on a short read (no phantom TOAs).
            break;
        }
        if (std::fread(&itype, 1, 4, batfile) != 4) {
            break;
        }
        swap4_bytes(reinterpret_cast<char*>(&itype));
        // Reference call: fread(raw_record, 25, 8, f) -> 8 items of 25
        // bytes (200 bytes total); the return value counts items (8).
        const std::size_t raw_read = std::fread(raw_record, 25, 8, batfile);
        const std::size_t dummy_read = std::fread(&dmyi, 1, 4, batfile);
        (void)dummy_read;
        if (raw_read < 8) {
            break;
        }
        ++record_index;
        (void)record_index;
        PHAMETRON_LOG_DEBUG("io.timfile", "JBO record type {}", itype);
        if (itype == 3 || itype == 0) {
            make_chars(raw_record, cbuf);
        } else if (itype == 1) {
            make_chars(raw_record, cbuf);
            swap8_bytes(reinterpret_cast<char*>(doubles + 3));
            swap8_bytes(reinterpret_cast<char*>(doubles + 4));
            swap8_bytes(reinterpret_cast<char*>(doubles + 5));
            if (nsite < 256) {
                std::strcpy(sites[nsite], cbuf[0]);
                std::strcpy(sites[nsite] + 8, cbuf[1]);
                std::strcpy(sites[nsite] + 16, cbuf[2]);
                for (std::size_t i = 0; i < std::strlen(sites[nsite]); ++i) {
                    if (sites[nsite][i] == ' ') {
                        sites[nsite][i] = '\0';
                    }
                }
                ++nsite;
            }
        } else if (itype == 2) {
            make_chars(raw_record, cbuf);
            for (int i = 0; i < 25; ++i) {
                if (i != 13) {
                    swap8_bytes(reinterpret_cast<char*>(doubles + i));
                }
            }
            const int site_index = static_cast<int>(doubles[4]) - 1;
            std::string site = "BAT";
            if (site_index >= 0 && site_index < nsite) {
                site = sites[site_index];
            }
            const long_double bat = static_cast<long_double>(
                date_to_mjd(static_cast<int>(doubles[0])) + doubles[1] / 86400.0);
            ToaInput toa;
            toa.site_arrival_time = MJD(bat);
            toa.toa_uncertainty_us = doubles[2];
            toa.parse_orig_error_us = doubles[2];
            toa.observing_frequency_mhz = doubles[3];
            toa.observatory_id = site;
            toa.source_archive = "UNKNOWN";
            toa.source_file = path;
            toa.source_line = 0;
            toa.barycentric_input = true;
            tim.toas.push_back(std::move(toa));
        }
    }
    std::fclose(batfile);
    PHAMETRON_LOG_INFO("io.timfile", "loaded JBO {}: {} TOAs", path, tim.toas.size());
    return tim;
}

void merge_tim_phase_jumps(TimingModel& model, const TimFileHeader& header)
{
    for (const TimFileHeader::TimPhaseJump& jump : header.phase_jumps) {
        PhaseJumpSpec spec;
        spec.dir = jump.dir;
        spec.anchor_index = jump.anchor_index;
        spec.mjd = 0;
        model.add_phase_jump(spec);
    }
}

} // namespace phametron
