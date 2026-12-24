// Tropospheric delay — port of TEMPO2 tropo.C (NMF mapping functions,
// zenith hydrostatic/wet delays, atmosphere/*.sap + *.zwd tables).
// Formula order and constants are verbatim (bit-exactness against tempo2).

#include "phametron/model/troposphere.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/units.hpp"

#include <dirent.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace phametron {

namespace {

bool equals_ignore_case(const std::string& a, const std::string& b)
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

// --- NMF mapping functions (tropo.C NMF_hydrostatic / NMF_wet) ---------------

double nmf_hydrostatic(double utc_mjd,
                       double site_latitude,
                       double site_height,
                       double source_elevation)
{
    const double avg_a[5] = { 1.2769934e-3,
                              1.2683230e-3,
                              1.2465397e-3,
                              1.2196049e-3,
                              1.2045996e-3 };
    const double avg_b[5] = { 2.9153695e-3,
                              2.9152299e-3,
                              2.9288445e-3,
                              2.9022565e-3,
                              2.9024912e-3 };
    const double avg_c[5] = { 62.610505e-3,
                              62.837393e-3,
                              63.721774e-3,
                              63.824265e-3,
                              64.258455e-3 };
    const double amp_a[5] = { 0.0,
                              1.2709626e-5,
                              2.6523662e-5,
                              3.4000452e-5,
                              4.1202191e-5 };
    const double amp_b[5] = { 0.0,
                              2.1414979e-5,
                              3.0160779e-5,
                              7.2562722e-5,
                              11.723375e-5 };
    const double amp_c[5] = { 0.0,
                              0.0128400e-5,
                              4.3497037e-5,
                              84.795348e-5,
                              170.37206e-5 };
    const double height_a = 2.53e-5;
    const double height_b = 5.49e-3;
    const double height_c = 1.14e-3;

    const double absolute_latitude = std::fabs(site_latitude) * 180.0 / M_PI;
    int lat_index_low = static_cast<int>(std::floor(absolute_latitude / 15.0)) - 1;
    int lat_index_high = lat_index_low;
    double lat_fraction = 0.0;
    if (lat_index_low < 0) {
        lat_index_low = lat_index_high = 0;
    } else if (lat_index_low >= 4) {
        lat_index_low = lat_index_high = 4;
    } else {
        lat_fraction = absolute_latitude / 15.0 - 1.0 - lat_index_low;
        lat_index_high = lat_index_low + 1;
    }

    const double season_phase = std::cos((utc_mjd - 53398.0) * 2.0 * M_PI / 365.25)
                                * (site_latitude < 0.0 ? -1.0 : 1.0);

    double a = 0.0, b = 0.0, c = 0.0;
    if (lat_index_low == lat_index_high) {
        a = avg_a[lat_index_low] - amp_a[lat_index_low] * season_phase;
        b = avg_b[lat_index_low] - amp_b[lat_index_low] * season_phase;
        c = avg_c[lat_index_low] - amp_c[lat_index_low] * season_phase;
    } else {
        a = lat_fraction * avg_a[lat_index_high]
            + (1.0 - lat_fraction) * avg_a[lat_index_low]
            - (lat_fraction * amp_a[lat_index_high]
               + (1.0 - lat_fraction) * amp_a[lat_index_low])
                  * season_phase;
        b = lat_fraction * avg_b[lat_index_high]
            + (1.0 - lat_fraction) * avg_b[lat_index_low]
            - (lat_fraction * amp_b[lat_index_high]
               + (1.0 - lat_fraction) * amp_b[lat_index_low])
                  * season_phase;
        c = lat_fraction * avg_c[lat_index_high]
            + (1.0 - lat_fraction) * avg_c[lat_index_low]
            - (lat_fraction * amp_c[lat_index_high]
               + (1.0 - lat_fraction) * amp_c[lat_index_low])
                  * season_phase;
    }

    const double sine_elevation = std::sin(source_elevation);
    const double basic =
        (1.0 + a / (1.0 + b / (1.0 + c)))
        / (sine_elevation + a / (sine_elevation + b / (sine_elevation + c)));
    const double height_correction =
        site_height * 1.0e-3
        * (1.0 / sine_elevation
           - (1.0 + height_a / (1.0 + height_b / (1.0 + height_c)))
                 / (sine_elevation
                    + height_a
                          / (sine_elevation + height_b / (sine_elevation + height_c))));
    return basic + height_correction;
}

double nmf_wet(double site_latitude, double source_elevation)
{
    const double a_table[5] = { 5.8021897e-4,
                                5.6794847e-4,
                                5.8118019e-4,
                                5.9727542e-4,
                                6.1641693e-4 };
    const double b_table[5] = { 1.4275268e-3,
                                1.5138625e-3,
                                1.4572752e-3,
                                1.5007428e-3,
                                1.7599082e-3 };
    const double c_table[5] = { 4.3472961e-2,
                                4.6729510e-2,
                                4.3908931e-2,
                                4.4626982e-2,
                                5.4736038e-2 };

    const double absolute_latitude = std::fabs(site_latitude) * 180.0 / M_PI;
    int lat_index_low = static_cast<int>(std::floor(absolute_latitude / 15.0)) - 1;
    int lat_index_high = lat_index_low;
    double lat_fraction = 0.0;
    if (lat_index_low < 0) {
        lat_index_low = lat_index_high = 0;
    } else if (lat_index_low >= 4) {
        lat_index_low = lat_index_high = 4;
    } else {
        lat_fraction = absolute_latitude / 15.0 - 1.0 - lat_index_low;
        lat_index_high = lat_index_low + 1;
    }

    double a = 0.0, b = 0.0, c = 0.0;
    if (lat_index_low == lat_index_high) {
        a = a_table[lat_index_low];
        b = b_table[lat_index_low];
        c = c_table[lat_index_low];
    } else {
        a = lat_fraction * a_table[lat_index_high]
            + (1.0 - lat_fraction) * a_table[lat_index_low];
        b = lat_fraction * b_table[lat_index_high]
            + (1.0 - lat_fraction) * b_table[lat_index_low];
        // TEMPO2 tropo.C uses b_table[high] for the c interpolation here —
        // replicated verbatim for bit-exactness.
        c = lat_fraction * b_table[lat_index_high]
            + (1.0 - lat_fraction) * c_table[lat_index_low];
    }
    const double sine_elevation = std::sin(source_elevation);
    return (1.0 + a / (1.0 + b / (1.0 + c)))
           / (sine_elevation + a / (sine_elevation + b / (sine_elevation + c)));
}

// --- Meteorological tables (tropo.C initialize_meteorology_table + the
//     TabulatedFunction linear interpolation) ---------------------------------

struct MetSample {
    double x;
    double y;
};

struct MetTable {
    std::string site_name;
    std::vector<MetSample> samples;
};

std::vector<MetTable> load_met_tables(const std::string& extension)
{
    std::vector<MetTable> tables;
    const char* phametron_root = std::getenv("TEMPO2");
    if (phametron_root == nullptr || phametron_root[0] == '\0') {
        return tables;
    }
    const std::string dir_path = std::string(phametron_root) + "/atmosphere";
    DIR* dir = opendir(dir_path.c_str());
    if (dir == nullptr) {
        return tables;
    }
    const std::string suffix = "." + extension;
    while (dirent* entry = readdir(dir)) {
        const std::string name = entry->d_name;
        if (name.size() <= suffix.size()
            || name.substr(name.size() - suffix.size()) != suffix) {
            continue;
        }
        const std::string file_path = dir_path + "/" + name;
        std::FILE* file = std::fopen(file_path.c_str(), "r");
        if (file == nullptr) {
            continue;
        }
        char line[1024];
        if (std::fgets(line, sizeof(line), file) == nullptr || line[0] != '#') {
            std::fclose(file);
            continue;
        }
        MetTable table;
        char site[256] = { 0 };
        if (std::sscanf(line + 1, "%255s", site) != 1) {
            std::fclose(file);
            continue;
        }
        table.site_name = site;
        while (std::fgets(line, sizeof(line), file) != nullptr) {
            if (line[0] == '#') {
                continue;
            }
            MetSample sample{};
            if (std::sscanf(line, "%lf %lf", &sample.x, &sample.y) == 2) {
                table.samples.push_back(sample);
            }
        }
        std::fclose(file);
        if (!table.samples.empty()) {
            tables.push_back(std::move(table));
        }
    }
    closedir(dir);
    return tables;
}

/// TabulatedFunction_getValue (linear interpolation inside the data range).
double tabulated_value(const MetTable& table, double x)
{
    const std::vector<MetSample>& samples = table.samples;
    if (samples.front().x > x) {
        return samples.front().y;
    }
    if (samples.back().x < x) {
        return samples.back().y;
    }
    int low = 0;
    int high = static_cast<int>(samples.size()) - 1;
    int mid = 0;
    do {
        mid = (low + high) / 2;
        if (samples[mid].x > x) {
            high = mid;
        } else {
            low = mid;
        }
    } while (high > low + 1);
    const int index = high;
    return (x - samples[index - 1].x) / (samples[index].x - samples[index - 1].x)
               * (samples[index].y - samples[index - 1].y)
           + samples[index - 1].y;
}

/// getMeteorologicalValue: first table matching the site within its MJD
/// range; 0.0 when no table covers the epoch (TEMPO2 behaviour).
double met_value(const std::vector<MetTable>& tables, const std::string& site, double mjd)
{
    for (const MetTable& table : tables) {
        if (!equals_ignore_case(table.site_name, site)) {
            continue;
        }
        if (table.samples.front().x <= mjd && table.samples.back().x >= mjd) {
            return tabulated_value(table, mjd);
        }
    }
    return 0.0;
}

} // namespace

double compute_tropospheric_delay(const TroposphereInput& input)
{
    // tropo.C: the geocentre never gets a tropospheric correction; the
    // "@"-site has no zenith vector (and never reaches this path).
    if (equals_ignore_case(input.site_name, "COE")) {
        return 0.0;
    }
    if (input.zenith_crs == nullptr || input.source_direction == nullptr
        || input.height_m == 0.0) {
        return 0.0;
    }

    const double dot_zenith = input.zenith_crs[0] * input.source_direction[0]
                              + input.zenith_crs[1] * input.source_direction[1]
                              + input.zenith_crs[2] * input.source_direction[2];
    const double source_elevation = std::asin(dot_zenith / input.height_m);

    static const std::vector<MetTable> sap_tables = load_met_tables("sap");
    static const std::vector<MetTable> zwd_tables = load_met_tables("zwd");

    double pressure = met_value(sap_tables, input.site_code, input.sat_mjd);
    if (pressure == 0.0) {
        pressure = 101.325; // TROP2 fallback (standard atmosphere, kPa)
    }

    const double zenith_delay_hydrostatic =
        0.02268 * pressure
        / (static_cast<double>(kSpeedOfLight)
           * (1.0 - 0.00266 * std::cos(input.latitude_rad) - 2.8e-7 * input.height_m));
    const double mapping_hydrostatic = nmf_hydrostatic(input.utc_mjd,
                                                       input.latitude_rad,
                                                       input.height_m,
                                                       source_elevation);
    const double zenith_delay_wet = met_value(zwd_tables, input.site_code, input.sat_mjd);
    const double mapping_wet = nmf_wet(input.latitude_rad, source_elevation);

    return zenith_delay_hydrostatic * mapping_hydrostatic
           + zenith_delay_wet * mapping_wet;
}

} // namespace phametron
