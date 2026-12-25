// Observatory table implementation — port of TEMPO2 observatory.C
// (readObservatoryFile + getObservatory) for the observatories.dat format.

#include "phametron/observatory/observatory.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <vector>

namespace phametron {

namespace {

std::string upper_copy(const std::string& s)
{
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        out.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    return out;
}

// TEMPO2 observatory.C ITRF_to_GRS80 (Vermeille 2004 geocentric->geodetic).
void itrf_to_grs80(Observatory& obs)
{
    constexpr double kGrs80A = 6378137.0;
    constexpr double kGrs80F = 1.0 / 298.257222101;
    const double p = (obs.x * obs.x + obs.y * obs.y) / (kGrs80A * kGrs80A);
    const double esq = kGrs80F * (2.0 - kGrs80F);
    const double q = (1.0 - esq) / (kGrs80A * kGrs80A) * obs.z * obs.z;
    const double r = (p + q - esq * esq) / 6.0;
    const double s = esq * esq * p * q / (4.0 * r * r * r);
    const double t = std::pow(1.0 + s + std::sqrt(s * (2.0 + s)), 1.0 / 3.0);
    const double u = r * (1.0 + t + 1.0 / t);
    const double v = std::sqrt(u * u + esq * esq * q);
    const double w = esq * (u + v - q) / (2.0 * v);
    const double k = std::sqrt(u + v + w * w) - w;
    const double d = k * std::sqrt(obs.x * obs.x + obs.y * obs.y) / (k + esq);

    obs.height_grs80 = (k + esq - 1.0) / k * std::sqrt(d * d + obs.z * obs.z);
    obs.latitude_grs80 = 2.0 * std::atan2(obs.z, d + std::sqrt(d * d + obs.z * obs.z));
    if (obs.y >= 0.0) {
        obs.longitude_grs80 =
            0.5 * M_PI
            - 2.0 * std::atan2(obs.x, std::sqrt(obs.x * obs.x + obs.y * obs.y) + obs.y);
    } else {
        obs.longitude_grs80 =
            -0.5 * M_PI
            + 2.0 * std::atan2(obs.x, std::sqrt(obs.x * obs.x + obs.y * obs.y) - obs.y);
    }
}

const std::vector<Observatory>& observatory_table()
{
    static const std::vector<Observatory> table = []() {
        const std::string data_root = runtime_data_root();
        if (data_root.empty()) {
            PHAMETRON_THROW(FileNotFound,
                            "PHAMETRON environment path is not set "
                            "(needed for observatory/observatories.dat)");
        }
        const std::string path = data_root + "/observatory/observatories.dat";
        std::FILE* f = std::fopen(path.c_str(), "r");
        if (f == nullptr) {
            PHAMETRON_THROW(FileNotFound,
                            "cannot open observatory file '{}' (errno {})",
                            path,
                            errno);
        }

        std::vector<Observatory> table;
        char line[1024];
        while (std::fgets(line, sizeof(line), f) != nullptr) {
            if (line[0] == '#') {
                continue;
            }
            Observatory obs;
            char name[128] = { 0 }, code[64] = { 0 }, clock_name[64] = { 0 };
            const int nread = std::sscanf(line,
                                          "%lf %lf %lf %127s %63s %63s",
                                          &obs.x,
                                          &obs.y,
                                          &obs.z,
                                          name,
                                          code,
                                          clock_name);
            if (nread <= 0) {
                continue; // blank line
            }
            if (nread < 5) {
                std::fclose(f);
                PHAMETRON_THROW(ClockFileError,
                                "observatory file '{}' has a malformed line: {}",
                                path,
                                line);
            }
            obs.name = name;
            obs.code = code;
            // TEMPO2: 5 columns -> clock name defaults to UTC(<code>).
            obs.clock_name = (nread == 5) ? ("UTC(" + obs.code + ")") : clock_name;
            itrf_to_grs80(obs);
            table.push_back(std::move(obs));
        }
        std::fclose(f);
        PHAMETRON_LOG_INFO("observatory",
                           "loaded {} observatories from {}",
                           table.size(),
                           path);
        return table;
    }();
    return table;
}

} // namespace

const Observatory& lookup_observatory(const std::string& site_code)
{
    const std::string key = upper_copy(resolve_observatory_alias(site_code));
    const std::vector<Observatory>& table = observatory_table();
    const auto it =
        std::find_if(table.begin(), table.end(), [&key](const Observatory& obs) {
            return upper_copy(obs.code) == key;
        });
    if (it == table.end()) {
        PHAMETRON_THROW(InvalidArgument, "unknown observatory code '{}'", site_code);
    }
    return *it;
}

} // namespace phametron
