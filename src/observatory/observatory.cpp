// Observatory table implementation — port of TEMPO2 observatory.C
// (readObservatoryFile + getObservatory) for the observatories.dat format.

#include "phametron/observatory/observatory.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <vector>

namespace phametron {

namespace {

std::string upper_copy(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        out.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    return out;
}

const std::vector<Observatory>& observatory_table() {
    static const std::vector<Observatory> table = []() {
        const char* tempo2_root = std::getenv("TEMPO2");
        if (tempo2_root == nullptr || tempo2_root[0] == '\0') {
            PHAMETRON_THROW(FileNotFound,
                            "TEMPO2 environment path is not set (needed for "
                            "observatory/observatories.dat)");
        }
        const std::string path =
            std::string(tempo2_root) + "/observatory/observatories.dat";
        std::FILE* f = std::fopen(path.c_str(), "r");
        if (f == nullptr) {
            PHAMETRON_THROW(FileNotFound,
                            "cannot open observatory file '{}' (errno {})", path, errno);
        }

        std::vector<Observatory> table;
        char line[1024];
        while (std::fgets(line, sizeof(line), f) != nullptr) {
            if (line[0] == '#') {
                continue;
            }
            Observatory obs;
            char name[128] = {0}, code[64] = {0}, clock_name[64] = {0};
            const int nread = std::sscanf(line, "%lf %lf %lf %127s %63s %63s",
                                          &obs.x, &obs.y, &obs.z, name, code, clock_name);
            if (nread <= 0) {
                continue; // blank line
            }
            if (nread < 5) {
                std::fclose(f);
                PHAMETRON_THROW(ClockFileError,
                                "observatory file '{}' has a malformed line: {}",
                                path, line);
            }
            obs.name = name;
            obs.code = code;
            // TEMPO2: 5 columns -> clock name defaults to UTC(<code>).
            obs.clock_name = (nread == 5) ? ("UTC(" + obs.code + ")") : clock_name;
            table.push_back(std::move(obs));
        }
        std::fclose(f);
        PHAMETRON_LOG_INFO("observatory", "loaded {} observatories from {}",
                           table.size(), path);
        return table;
    }();
    return table;
}

} // namespace

const Observatory& lookup_observatory(const std::string& site_code) {
    const std::string key = upper_copy(site_code);
    const std::vector<Observatory>& table = observatory_table();
    const auto it = std::find_if(table.begin(), table.end(),
                                 [&key](const Observatory& obs) {
                                     return upper_copy(obs.code) == key;
                                 });
    if (it == table.end()) {
        PHAMETRON_THROW(InvalidArgument, "unknown observatory code '{}'", site_code);
    }
    return *it;
}

} // namespace phametron
