// TOA selection / deletion rules — ports of the TEMPO2 pre-process
// selection machinery (readTimfile.C delete file, preProcessSimple.C
// filter/pass flag matching, preProcess.C modify/select files).

#include "phametron/model/toa_selection.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/model/timing_model.hpp"

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace phametron {

namespace {

/// Does the TOA carry `flag_id` with value `value`? (flag_id includes the
/// leading '-', as written in .par/.tim/command lines.)
bool toa_has_flag(const ToaInput& toa,
                  const std::string& flag_id,
                  const std::string& value)
{
    for (const ToaFlag& flag : toa.flags) {
        if ("-" + flag.name == flag_id && flag.value == value) {
            return true;
        }
    }
    return false;
}

/// Case-insensitive ASCII equality (TEMPO2 uses strcasecmp in several
/// select-file clauses).
bool iequals(const std::string& a, const std::string& b)
{
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(a[i]))
            != std::tolower(static_cast<unsigned char>(b[i]))) {
            return false;
        }
    }
    return true;
}

/// Find the first flag named `flag_id` (with leading '-') on a TOA; returns
/// nullptr when the TOA carries no such flag. Mirrors the reference loops
/// that stop at the first matching flag.
const ToaFlag* find_flag(const ToaInput& toa, const std::string& flag_id)
{
    for (const ToaFlag& flag : toa.flags) {
        if ("-" + flag.name == flag_id) {
            return &flag;
        }
    }
    return nullptr;
}

/// `PROCESS -flag value <action> v1 v2` (preProcess.C processFlag): act on
/// every TOA carrying exactly `-flag value`.
///   mjdpass   delete unless v1 <= SAT <= v2
///   reject    delete unconditionally
///   mjdreject delete when v1 <= SAT <= v2
///   errpass   delete unless v1 <= TOAERR <= v2
///   errreject delete when v1 <= TOAERR <= v2
///   freqpass  delete unless v1 <= FREQ <= v2
///   freqreject delete when v1 <= FREQ <= v2
void apply_process_flag(std::vector<ToaInput>& toas,
                        const std::string& flag_id,
                        const std::string& flag_value,
                        const std::string& action,
                        double v1,
                        double v2)
{
    for (ToaInput& toa : toas) {
        if (toa.is_deleted) {
            continue;
        }
        bool found = false;
        for (const ToaFlag& flag : toa.flags) {
            if ("-" + flag.name == flag_id && flag.value == flag_value) {
                found = true;
                break;
            }
        }
        if (!found) {
            continue;
        }
        const double sat = static_cast<double>(toa.site_arrival_time.days);
        const double err = toa.toa_uncertainty_us;
        const double freq = toa.observing_frequency_mhz;
        if (iequals(action, "mjdpass") && (sat < v1 || sat > v2)) {
            toa.is_deleted = true;
        }
        if (iequals(action, "reject")) {
            toa.is_deleted = true;
        }
        if (iequals(action, "mjdreject") && sat >= v1 && sat <= v2) {
            toa.is_deleted = true;
        }
        if (iequals(action, "errpass") && (err < v1 || err > v2)) {
            toa.is_deleted = true;
        }
        if (iequals(action, "errreject") && err >= v1 && err <= v2) {
            toa.is_deleted = true;
        }
        if (iequals(action, "freqpass") && (freq < v1 || freq > v2)) {
            toa.is_deleted = true;
        }
        if (iequals(action, "freqreject") && freq >= v1 && freq <= v2) {
            toa.is_deleted = true;
        }
    }
}

/// `LOGIC -flag EXIST PASS|REJECT` or `LOGIC -flag <op> <value> REJECT`
/// (preProcess.C logicFlag). EXIST PASS deletes TOAs lacking the flag;
/// EXIST REJECT deletes TOAs carrying it. Numeric clauses parse the flag
/// value as a double and delete when `value <op> value2` holds for
/// op in { >, <, = } (only when the trailing word is REJECT).
void apply_logic_flag(std::vector<ToaInput>& toas,
                      const std::string& flag_id,
                      const std::string& s1,
                      const std::string& s2,
                      const std::string& s3)
{
    for (ToaInput& toa : toas) {
        if (toa.is_deleted) {
            continue;
        }
        const ToaFlag* flag = find_flag(toa, flag_id);
        if (flag == nullptr) {
            if (iequals(s1, "EXIST") && iequals(s2, "PASS")) {
                toa.is_deleted = true;
            }
            continue;
        }
        if (iequals(s1, "EXIST")) {
            if (iequals(s2, "REJECT")) {
                toa.is_deleted = true;
            }
            continue;
        }
        // Numeric comparison clause; the reference only applies it when the
        // fourth word is REJECT.
        char* end = nullptr;
        const double val = std::strtod(flag->value.c_str(), &end);
        if (end == flag->value.c_str()) {
            continue; // not a number -> sscanf fails and nothing happens
        }
        if (!iequals(s3, "REJECT")) {
            continue;
        }
        char* end2 = nullptr;
        const double val2 = std::strtod(s2.c_str(), &end2);
        if (end2 == s2.c_str()) {
            continue;
        }
        if (s1 == ">" && val > val2) {
            toa.is_deleted = true;
        } else if (s1 == "<" && val < val2) {
            toa.is_deleted = true;
        } else if (s1 == "=" && val == val2) {
            toa.is_deleted = true;
        }
    }
}

/// `PROCESS SIMUL -flag v1 v2 mode [tdiff]` (preProcess.C
/// processSimultaneous). Pairs TOAs within `tdiff` seconds (default 60) that
/// carry `-flag v1` and `-flag v2` respectively:
///   mode "only"   keep only TOAs that have such a partner (delete rest)
///   mode "toaerr" delete the noisier TOA of each pair
///   mode "1"      delete the second TOA of the pair
///   mode "2"      delete the first TOA of the pair
void apply_process_simul(std::vector<ToaInput>& toas,
                         const std::string& flag_id,
                         const std::string& s2,
                         const std::string& s3,
                         const std::string& s4,
                         double tdiff_seconds)
{
    const bool only = iequals(s4, "only");
    const std::size_t n = toas.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (only) {
            bool simul = false;
            for (std::size_t j = 0; j < n && !simul; ++j) {
                if (i == j) {
                    continue;
                }
                const double dt =
                    std::fabs(static_cast<double>(toas[i].site_arrival_time.days)
                              - static_cast<double>(toas[j].site_arrival_time.days));
                if (dt * 86400.0 >= tdiff_seconds) {
                    continue;
                }
                const bool i_is_v1 =
                    !toas[i].is_deleted && toa_has_flag(toas[i], flag_id, s2);
                const bool j_is_v1 =
                    !toas[j].is_deleted && toa_has_flag(toas[j], flag_id, s2);
                const bool i_is_v2 =
                    !toas[i].is_deleted && toa_has_flag(toas[i], flag_id, s3);
                const bool j_is_v2 =
                    !toas[j].is_deleted && toa_has_flag(toas[j], flag_id, s3);
                if ((i_is_v1 && j_is_v2) || (i_is_v2 && j_is_v1)) {
                    simul = true;
                }
            }
            if (!simul) {
                toas[i].is_deleted = true;
            }
            continue;
        }
        // Pair-processing modes: the reference walks all ordered pairs
        // (i, j) and skips any pair where either TOA was already deleted.
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) {
                continue;
            }
            const double dt =
                std::fabs(static_cast<double>(toas[i].site_arrival_time.days)
                          - static_cast<double>(toas[j].site_arrival_time.days));
            if (dt * 86400.0 >= tdiff_seconds) {
                continue;
            }
            const bool match = !toas[i].is_deleted && !toas[j].is_deleted
                               && toa_has_flag(toas[i], flag_id, s2)
                               && toa_has_flag(toas[j], flag_id, s3);
            if (!match) {
                continue;
            }
            if (iequals(s4, "toaerr")) {
                if (toas[i].toa_uncertainty_us < toas[j].toa_uncertainty_us) {
                    toas[j].is_deleted = true;
                } else {
                    toas[i].is_deleted = true;
                }
            } else if (iequals(s4, "1")) {
                toas[j].is_deleted = true;
            } else if (iequals(s4, "2")) {
                toas[i].is_deleted = true;
            }
        }
    }
}

std::vector<std::string> split_whitespace(const std::vector<std::string>& pieces)
{
    std::vector<std::string> tokens;
    for (const std::string& piece : pieces) {
        std::istringstream stream(piece);
        std::string token;
        while (stream >> token) {
            tokens.push_back(token);
        }
    }
    return tokens;
}

} // namespace

void apply_delete_file(std::vector<ToaInput>& toas, const std::string& path)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open delete file '{}' (errno {})",
                        path,
                        errno);
    }
    std::string token;
    while (file >> token) {
        char* end = nullptr;
        const double sat_input = std::strtod(token.c_str(), &end);
        if (end == token.c_str()) {
            continue;
        }
        for (ToaInput& toa : toas) {
            if (std::fabs(static_cast<double>(toa.site_arrival_time.days) - sat_input)
                < 0.001) {
                toa.is_deleted = true;
            }
        }
    }
}

void apply_filter_flags(std::vector<ToaInput>& toas, const std::vector<std::string>& raw)
{
    const std::vector<std::string> tokens = split_whitespace(raw);
    std::string flag_id;
    for (const std::string& token : tokens) {
        if (token[0] == '-') {
            flag_id = token; // a `-flag` token starts a new condition
            continue;
        }
        if (flag_id.empty()) {
            continue;
        }
        for (ToaInput& toa : toas) {
            if (toa_has_flag(toa, flag_id, token)) {
                toa.is_deleted = true;
            }
        }
    }
}

void apply_pass_flags(std::vector<ToaInput>& toas, const std::vector<std::string>& raw)
{
    const std::vector<std::string> tokens = split_whitespace(raw);
    for (ToaInput& toa : toas) {
        bool found = false;
        std::string flag_id;
        for (const std::string& token : tokens) {
            if (token[0] == '-') {
                flag_id = token;
                continue;
            }
            if (!flag_id.empty() && toa_has_flag(toa, flag_id, token)) {
                found = true;
                break;
            }
        }
        if (!found) {
            toa.is_deleted = true;
        }
    }
}

void apply_modify_file(std::vector<ToaInput>& toas, const std::string& path)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open modify file '{}' (errno {})",
                        path,
                        errno);
    }
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream stream(line);
        std::string flag_id;
        std::string old_value;
        double mjd1 = 0;
        double mjd2 = 0;
        std::string new_value;
        if (!(stream >> flag_id >> old_value >> mjd1 >> mjd2 >> new_value)) {
            continue;
        }
        for (ToaInput& toa : toas) {
            const double sat = static_cast<double>(toa.site_arrival_time.days);
            if (!(sat > mjd1 && sat < mjd2)) {
                continue;
            }
            for (ToaFlag& flag : toa.flags) {
                if ("-" + flag.name == flag_id && flag.value == old_value) {
                    flag.value = new_value;
                }
            }
        }
    }
}

void apply_select_file(std::vector<ToaInput>& toas, const std::string& path)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open select file '{}' (errno {})",
                        path,
                        errno);
    }
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream stream(line);
        std::string action; // PASS | REJECT | PROCESS | LOGIC
        std::string field;  // MJD | TOAERR | FREQ | -flag | SIMUL
        if (!(stream >> action >> field)) {
            continue;
        }
        if (action == "PROCESS" && field == "SIMUL") {
            // PROCESS SIMUL -flag vA vB mode [tdiff]
            std::string flag_id;
            std::string vA;
            std::string vB;
            std::string mode;
            double tdiff = 60.0;
            if (!(stream >> flag_id >> vA >> vB >> mode)) {
                continue; // reference: nread != 6 && nread != 7 -> skip line
            }
            if (stream >> tdiff) {
                // seventh token present: use it
            } else {
                tdiff = 60.0;
            }
            apply_process_simul(toas, flag_id, vA, vB, mode, tdiff);
            continue;
        }
        if (action == "PROCESS" && field[0] == '-') {
            // PROCESS -flag value action [v1 v2]
            std::string flag_value;
            std::string clause;
            double v1 = 0;
            double v2 = 0;
            if (!(stream >> flag_value >> clause)) {
                continue;
            }
            stream >> v1 >> v2;
            apply_process_flag(toas, field, flag_value, clause, v1, v2);
            continue;
        }
        if (iequals(action, "LOGIC") && field[0] == '-') {
            // LOGIC -flag s1 s2 [s3]
            std::string s1;
            std::string s2;
            std::string s3;
            stream >> s1 >> s2 >> s3;
            apply_logic_flag(toas, field, s1, s2, s3);
            continue;
        }
        if (action == "PASS" && field[0] == '-') {
            // PASS -flag v1 v2 ...: keep TOAs carrying that flag with one
            // of the listed values.
            std::vector<std::string> values;
            std::string value;
            while (stream >> value) {
                values.push_back(value);
            }
            for (ToaInput& toa : toas) {
                if (toa.is_deleted) {
                    continue;
                }
                bool found = false;
                for (const ToaFlag& flag : toa.flags) {
                    if ("-" + flag.name != field) {
                        continue;
                    }
                    for (const std::string& candidate : values) {
                        if (flag.value == candidate) {
                            found = true;
                            break;
                        }
                    }
                    if (found) {
                        break;
                    }
                }
                if (!found) {
                    toa.is_deleted = true;
                }
            }
            continue;
        }
        double v1 = 0;
        double v2 = 0;
        if (!(stream >> v1 >> v2)) {
            continue;
        }
        if (field == "MJD") {
            const bool pass = action == "PASS";
            for (ToaInput& toa : toas) {
                if (toa.is_deleted) {
                    continue;
                }
                const double sat = static_cast<double>(toa.site_arrival_time.days);
                const bool inside = sat >= v1 && sat <= v2;
                if ((pass && !inside) || (!pass && inside)) {
                    toa.is_deleted = true;
                }
            }
        } else if (field == "TOAERR") {
            const bool pass = action == "PASS";
            for (ToaInput& toa : toas) {
                if (toa.is_deleted) {
                    continue;
                }
                const double err = toa.toa_uncertainty_us;
                const bool inside = err >= v1 && err <= v2;
                if ((pass && !inside) || (!pass && inside)) {
                    toa.is_deleted = true;
                }
            }
        } else if (field == "FREQ") {
            const bool pass = action == "PASS";
            for (ToaInput& toa : toas) {
                if (toa.is_deleted) {
                    continue;
                }
                const double freq = toa.observing_frequency_mhz;
                const bool inside = freq >= v1 && freq <= v2;
                if ((pass && !inside) || (!pass && inside)) {
                    toa.is_deleted = true;
                }
            }
        }
    }
}


namespace {

std::vector<std::string> split_tokens_simple(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream stream(text);
    std::string token;
    while (stream >> token) {
        out.push_back(token);
    }
    return out;
}

} // namespace

void apply_par_toa_offsets(const TimingModel& model, std::vector<ToaInput>& toas)
{
    const long_double f0 = model.numeric_or("F0", 0.0L);
    for (ToaInput& toa : toas) {
        // preProcessSimple2: sat += ((phaseOffset / F0) / SECDAY).
        if (toa.phase_offset_cycles != 0.0 && f0 != 0.0L) {
            toa.site_arrival_time.days +=
                (static_cast<long_double>(toa.phase_offset_cycles) / f0) / 86400.0L;
        }
        for (const PulsarParConfig::ToffsetSpec& spec : model.config().toffsets) {
            const double freq = toa.observing_frequency_mhz;
            const double sat = static_cast<double>(toa.site_arrival_time.days);
            if (!(spec.f1 == 0.0 || freq > spec.f1)) {
                continue;
            }
            if (!(spec.f2 == 0.0 || freq < spec.f2)) {
                continue;
            }
            if (!(spec.t1 == 0.0 || sat > spec.t1)) {
                continue;
            }
            if (!(spec.t2 == 0.0 || sat < spec.t2)) {
                continue;
            }
            const std::string offset_site = resolve_observatory_alias(spec.site);
            const std::string obs_site = resolve_observatory_alias(toa.observatory_id);
            if (offset_site != "0" && offset_site != obs_site) {
                continue;
            }
            bool use = true;
            if (!spec.flags.empty()) {
                use = false;
                const std::vector<std::string> tokens = split_tokens_simple(spec.flags);
                for (std::size_t t = 0; t < tokens.size(); ++t) {
                    const std::string& token = tokens[t];
                    if (token.empty() || token[0] != '-'
                        || (token.size() > 1
                            && std::isdigit(static_cast<unsigned char>(token[1])) != 0)) {
                        continue;
                    }
                    if (t + 1 >= tokens.size()) {
                        break;
                    }
                    const std::string& value = tokens[++t];
                    for (const ToaFlag& flag : toa.flags) {
                        if (("-" + flag.name) == token && flag.value == value) {
                            use = true;
                            break;
                        }
                    }
                    if (use) {
                        break;
                    }
                }
            }
            if (use) {
                const double delta_days = spec.offset / 86400.0;
                toa.site_arrival_time.days += static_cast<long_double>(delta_days);
            }
        }
    }
}

void apply_toa_flag_time_offsets(std::vector<ToaInput>& toas)
{
    for (ToaInput& toa : toas) {
        for (const ToaFlag& flag : toa.flags) {
            if (flag.name != "to") {
                continue;
            }
            const long_double value =
                static_cast<long_double>(std::strtold(flag.value.c_str(), nullptr));
            toa.site_arrival_time.days += value / 86400.0L;
        }
    }
}

} // namespace phametron
