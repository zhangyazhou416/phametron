// .tim reader — TEMPO2 FORMAT 1/2, directives M1 subset.
// See io/timfile.hpp for the grammar this implements.

#include "phametron/io/timfile.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/parameter.hpp"

#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace phametron {

namespace {

/// Split on whitespace (collapsed), preserving nothing but the tokens.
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

/// Strip a trailing '!' comment from a raw line and report a leading '!'
/// deletion marker. Deletion convention notes (docs/DEVIATIONS.md):
///   - TEMPO1/psrchive write "!..." at line start to mark deleted TOAs;
///     TEMPO2 itself does NOT honor it (it mis-parses such lines), so this
///     is a deliberate superset behavior.
///   - TEMPO2 comments are lines starting with 'C' or '#'; TEMPO1 also
///     allows trailing "! comment". Both are supported here.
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
        ++start; // the marker itself; the rest of the line is a normal TOA
    }
    std::string_view body(line.data() + start, line.size() - start);
    const std::size_t bang = body.find('!');
    if (bang != std::string_view::npos) {
        body = body.substr(0, bang); // trailing comment
    }
    return std::string(body);
}

/// Parse a SAT token with the calendar-vs-MJD sanity check.
/// TEMPO2 accepts calendar SATs (yyyymmdd.hh), which look like ordinary
/// numbers to strtold — a plain parse would silently read "20251222.1" as
/// MJD 20 million. Real MJDs are < 70000, so anything above 100000 is a
/// calendar date: rejected with a clear message until the calendar decoder
/// lands (M2, with the observatory work).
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

/// TEMPO2 readTimfile.C flag boundary rule: a '-' starts a new flag only
/// when the next character is NOT a digit — negative numeric values like
/// `-tely -2000000` are values, not flag names.
bool looks_like_flag_token(const std::string& token)
{
    return !token.empty() && token[0] == '-'
           && (token.size() == 1
               || std::isdigit(static_cast<unsigned char>(token[1])) == 0);
}

/// Parse one FORMAT 1 TOA line:
///   archive freq SAT err site [-flag value ...]
/// ('!' deletion markers are handled before tokenization — see
/// strip_comment_and_deletion.)
ToaInput parse_format1_line(const std::vector<std::string>& tokens,
                            const std::string& path,
                            int line_number,
                            bool is_deleted)
{
    ToaInput toa;
    toa.is_deleted = is_deleted;
    if (tokens.size() < 5) {
        PHAMETRON_THROW(
            TimFileError,
            "FORMAT 1 TOA line needs at least 5 fields (archive freq SAT err site), "
            "got {} at {}:{}",
            tokens.size(),
            path,
            line_number);
    }
    toa.source_archive = tokens[0];
    toa.observing_frequency_mhz = std::strtod(tokens[1].c_str(), nullptr);
    toa.site_arrival_time = parse_tim_sat(tokens[2], path, line_number);
    toa.toa_uncertainty_us = std::strtod(tokens[3].c_str(), nullptr);
    toa.observatory_id = tokens[4];

    // Optional trailing `-flag value` pairs (same grammar as FORMAT 2).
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
        toa.flags.push_back({ flag_name, flag_value });
    }
    return toa;
}

/// Parse one FORMAT 2 TOA line:
///   site freq SAT err [D] [-flag value ...]
ToaInput parse_format2_line(const std::vector<std::string>& tokens,
                            const std::string& path,
                            int line_number,
                            bool is_deleted)
{
    if (tokens.size() < 4) {
        PHAMETRON_THROW(TimFileError,
                        "FORMAT 2 TOA line needs at least 4 fields (site freq SAT err), "
                        "got {} at {}:{}",
                        tokens.size(),
                        path,
                        line_number);
    }
    ToaInput toa;
    toa.is_deleted = is_deleted;
    toa.observatory_id = tokens[0];
    toa.observing_frequency_mhz = std::strtod(tokens[1].c_str(), nullptr);
    toa.site_arrival_time = parse_tim_sat(tokens[2], path, line_number);
    toa.toa_uncertainty_us = std::strtod(tokens[3].c_str(), nullptr);

    std::size_t next = 4;
    if (next < tokens.size() && tokens[next] == "D") {
        toa.is_deleted = true;
        ++next;
    }
    // Flags come in `-name value` pairs; a lone trailing `-name` is tolerated
    // with an empty value (TEMPO2 allows valueless flags). Negative numeric
    // values (-2000000) are values, not flags (looks_like_flag_token).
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
        toa.flags.push_back({ flag_name, flag_value });
    }
    return toa;
}

/// Known .tim directives. TEMPO2 matches by keyword, not by "is alphabetic":
/// FORMAT 2 TOA lines start with a site name like "PKS", so keyword matching
/// is the only correct discriminator.
bool is_directive_keyword(const std::string& token)
{
    const std::string upper = normalize_param_name(token);
    return upper == "MODE" || upper == "FORMAT" || upper == "TIME" || upper == "EPOCH"
           || upper == "TRACK" || upper == "TOFFSET" || upper == "JUMP" || upper == "SKIP"
           || upper == "NOSKIP" || upper == "TIMEOFFSET" || upper == "END"
           || upper == "GLOBAL_EFAC" || upper == "T2EFAC" || upper == "T2EQUAD";
}

void apply_directive(TimFile& tim,
                     const std::vector<std::string>& tokens,
                     const std::string& path,
                     int line_number)
{
    const std::string& directive = tokens[0];
    const std::string upper = normalize_param_name(directive);

    if (upper == "MODE") {
        if (tokens.size() < 2) {
            PHAMETRON_THROW(TimFileError,
                            "MODE needs an argument at {}:{}",
                            path,
                            line_number);
        }
        tim.header.mode = std::atoi(tokens[1].c_str());
        tim.header.mode_set = true;
    } else if (upper == "FORMAT") {
        if (tokens.size() < 2) {
            PHAMETRON_THROW(TimFileError,
                            "FORMAT needs an argument at {}:{}",
                            path,
                            line_number);
        }
        tim.header.format = std::atoi(tokens[1].c_str());
        if (tim.header.format != 1 && tim.header.format != 2) {
            PHAMETRON_THROW(UnsupportedFormat,
                            "unknown FORMAT {} at {}:{} (expected 1 or 2)",
                            tokens[1],
                            path,
                            line_number);
        }
    } else if (upper == "GLOBAL_EFAC") {
        // readTimfile.C:540: global error multiplying factor (psr.T2globalEfac).
        if (tokens.size() < 2) {
            PHAMETRON_THROW(TimFileError,
                            "GLOBAL_EFAC needs an argument at {}:{}",
                            path,
                            line_number);
        }
        tim.header.noise.t2_global_efac = std::strtod(tokens[1].c_str(), nullptr);
    } else if (upper == "T2EFAC" || upper == "T2EQUAD") {
        // readTimfile.C:543+: same pools as the .par lines ("NAME ID VAL err");
        // the .par is read first, so entries appended here land after those.
        if (tokens.size() < 4) {
            PHAMETRON_THROW(TimFileError,
                            "{} needs '<flagID> <flagVal> <value>' at {}:{}",
                            directive,
                            path,
                            line_number);
        }
        NoiseSpec spec;
        spec.flag_id = tokens[1];
        spec.flag_val = tokens[2];
        spec.value = std::strtod(tokens[3].c_str(), nullptr);
        if (upper == "T2EFAC") {
            tim.header.noise.t2_efac.push_back(std::move(spec));
        } else {
            tim.header.noise.t2_equad.push_back(std::move(spec));
        }
    } else if (upper == "TIME" || upper == "EPOCH" || upper == "TRACK"
               || upper == "TOFFSET" || upper == "JUMP" || upper == "SKIP"
               || upper == "NOSKIP" || upper == "TIMEOFFSET") {
        PHAMETRON_THROW(NotImplemented,
                        "directive '{}' at {}:{} arrives with the fit milestones (M4) — "
                        "remove it or split the file for M1 processing",
                        directive,
                        path,
                        line_number);
    } else {
        PHAMETRON_LOG_WARN("io.timfile",
                           "unknown directive '{}' at {}:{} — ignored",
                           directive,
                           path,
                           line_number);
    }
}

} // namespace

TimFile read_tim_file(const std::string& path)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open tim file '{}' (errno {})",
                        path,
                        errno);
    }

    TimFile tim;
    tim.header.source_path = path;

    std::string raw_line;
    int line_number = 0;
    while (std::getline(file, raw_line)) {
        ++line_number;
        // Trim leading whitespace, then check TEMPO2 comment prefixes ('C', '#')
        // before anything else (a 'C0'-style site name must not be mistaken
        // for a comment; only a comment when the line STARTS with C/#).
        std::size_t first_char = raw_line.find_first_not_of(" \t\r");
        if (first_char == std::string::npos) {
            continue;
        }
        if (raw_line[first_char] == '#'
            || (raw_line[first_char] == 'C'
                && (first_char + 1 >= raw_line.size()
                    || std::isspace(static_cast<unsigned char>(raw_line[first_char + 1]))
                           != 0))) {
            continue;
        }

        bool line_deleted = false;
        const std::string line = strip_comment_and_deletion(raw_line, line_deleted);
        std::vector<std::string> tokens = split_whitespace(line);
        if (tokens.empty()) {
            continue;
        }

        if (is_directive_keyword(tokens[0])) {
            apply_directive(tim, tokens, path, line_number);
            continue;
        }

        ToaInput toa = (tim.header.format == 1)
                           ? parse_format1_line(tokens, path, line_number, line_deleted)
                           : parse_format2_line(tokens, path, line_number, line_deleted);
        toa.source_file = path;
        toa.source_line = line_number;
        tim.toas.push_back(std::move(toa));
    }

    PHAMETRON_LOG_INFO("io.timfile",
                       "loaded {}: {} TOAs (FORMAT {}, MODE {})",
                       path,
                       tim.toas.size(),
                       tim.header.format,
                       tim.header.mode);
    return tim;
}

} // namespace phametron
