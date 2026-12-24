// TOA selection / deletion rules — ports of the TEMPO2 pre-process
// selection machinery (readTimfile.C delete file, preProcessSimple.C
// filter/pass flag matching, preProcess.C modify/select files).

#include "phametron/model/toa_selection.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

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
        std::string action; // PASS or REJECT
        std::string field;  // MJD | TOAERR | FREQ | -flag
        if (!(stream >> action >> field)) {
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

} // namespace phametron
