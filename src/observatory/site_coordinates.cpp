// Site coordinates in the celestial frame — port of TEMPO2 get_obsCoord.C
// get_obsCoord_IAU2000B + eop.C (get_EOP), using the vendored IAU SOFA
// library (textbook IAU 2000B T2C chain, c2t00b) instead of TEMPO2's
// Fortran-ABI wrappers (same functions, same numbers).
//
// Variable names in the SOFA calls follow the IAU conventions:
//   ITRS  = International Terrestrial Reference System (Earth-fixed)
//   CRS   = Celestial Reference System (inertial)
//   TIO   = Terrestrial Intermediate Origin
//   T2C   = celestial-to-terrestrial rotation matrix

#include "phametron/observatory/observatory.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/units.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <string>
#include <vector>

extern "C" {
#include "sofa.h"
}

namespace phametron {

namespace {

struct EopSample {
    double mjd = 0;  ///< Modified Julian Date
    double xp = 0;   ///< polar motion x (rad)
    double yp = 0;   ///< polar motion y (rad)
    double dut1 = 0; ///< UT1 - UTC (s)
};

constexpr const char* kDefaultEopFile = "/earth/eopc04_IAU2000.62-now";

/// eop.C load_EOP: parse the IERS C04 fixed-format file (both the old and
/// the current column layouts; see eop.C).
void load_eop_file(std::vector<EopSample>& samples, const std::string& eop_file)
{
    const char* phametron_root = std::getenv("TEMPO2");
    if (phametron_root == nullptr || phametron_root[0] == '\0') {
        PHAMETRON_THROW(FileNotFound,
                        "TEMPO2 environment path is not set (needed for the "
                        "EOP file)");
    }
    const std::string path = std::string(phametron_root) + "/" + eop_file;
    std::FILE* file = std::fopen(path.c_str(), "r");
    if (file == nullptr) {
        PHAMETRON_THROW(FileNotFound, "cannot open EOP file '{}'", path);
    }

    char line[1024];
    int file_format = 0; // 0 = old fixed columns, 1 = current C04 columns
    while (std::fgets(line, sizeof(line), file) != nullptr) {
        int year = 0;
        if (std::sscanf(line, "%d", &year) == 1 && year > 1966 && year < 3000) {
            EopSample sample;
            if (file_format == 0) {
                // Old layout: fixed column offsets (eop.C).
                char mjd_text[8] = { 0 };
                char xp_text[12] = { 0 };
                char yp_text[12] = { 0 };
                char dut1_text[14] = { 0 };
                std::memcpy(mjd_text, line + 17, 5);
                std::memcpy(xp_text, line + 22, 9);
                std::memcpy(yp_text, line + 31, 9);
                std::memcpy(dut1_text, line + 40, 10);
                if (std::sscanf(mjd_text, "%lf", &sample.mjd) != 1
                    || std::sscanf(xp_text, "%lf", &sample.xp) != 1
                    || std::sscanf(yp_text, "%lf", &sample.yp) != 1
                    || std::sscanf(dut1_text, "%lf", &sample.dut1) != 1) {
                    std::fclose(file);
                    PHAMETRON_THROW(ClockFileError, "error parsing EOP file '{}'", path);
                }
            } else {
                // Current layout: YYYY MM DD MJD xp yp UT1-UTC ...
                int month = 0;
                int day = 0;
                if (std::sscanf(line,
                                "%d %d %d %lf %lf %lf %lf",
                                &year,
                                &month,
                                &day,
                                &sample.mjd,
                                &sample.xp,
                                &sample.yp,
                                &sample.dut1)
                    != 7) {
                    std::fclose(file);
                    PHAMETRON_THROW(ClockFileError, "error parsing EOP file '{}'", path);
                }
                (void)month;
                (void)day;
            }
            sample.xp *= M_PI / (180.0 * 60.0 * 60.0);
            sample.yp *= M_PI / (180.0 * 60.0 * 60.0);
            samples.push_back(sample);
        } else if (std::strstr(line, "FORMAT(3(I4),I7,2(F11.6),2(F12.7)") != nullptr) {
            file_format = 1; // current C04 layout
        } else if (std::strstr(line, "FORMAT(2X,I4,2X,A4,I3,2X,I5,2F9.6,F10.7")
                   != nullptr) {
            file_format = 0; // older layout (eop.C warning path)
        }
    }
    std::fclose(file);
    if (samples.empty()) {
        PHAMETRON_THROW(ClockFileError, "EOP file '{}' contains no samples", path);
    }
}

const std::vector<EopSample>& eop_samples(const std::string& eop_file)
{
    static std::map<std::string, std::vector<EopSample>> cache;
    static std::mutex cache_mutex;
    const std::string key = eop_file.empty() ? std::string(kDefaultEopFile) : eop_file;
    std::lock_guard<std::mutex> lock(cache_mutex);
    auto it = cache.find(key);
    if (it == cache.end()) {
        std::vector<EopSample> samples;
        load_eop_file(samples, key);
        it = cache.emplace(key, std::move(samples)).first;
    }
    return it->second;
}

} // namespace

EarthOrientation get_eop(double utc_mjd, const std::string& eop_file)
{
    const std::vector<EopSample>& samples = eop_samples(eop_file);
    const int sample_count = static_cast<int>(samples.size());
    EarthOrientation result;

    // eop.C get_EOP: clamp to the series ends, then linearly interpolate.
    double mjd = utc_mjd;
    int clamped_index = -1;
    if (samples[0].mjd > mjd) {
        clamped_index = 0;
    } else if (samples[sample_count - 1].mjd <= mjd) {
        clamped_index = sample_count - 1;
    }
    if (clamped_index >= 0) {
        result.xp = samples[clamped_index].xp;
        result.yp = samples[clamped_index].yp;
        result.dut1 = samples[clamped_index].dut1;
        mjd = samples[clamped_index].mjd;
    }

    // First sample strictly after mjd.
    int first_after = 0;
    while (first_after < sample_count && samples[first_after].mjd <= mjd) {
        ++first_after;
    }
    // eop.C reads samples[first_after] unconditionally; with mjd clamped to
    // the last sample that index is sample_count — guard the read at the
    // upper end (the derivative is unused there).
    const int upper_index = first_after < sample_count ? first_after : sample_count - 1;
    const int lower_index = upper_index > 0 ? upper_index - 1 : 0;

    // A leap second shows up as a ~1 s jump in UT1-UTC at the sample
    // boundary: remove it before differencing/interpolating.
    double leap_jump = 0.0;
    if (samples[upper_index].dut1 - samples[lower_index].dut1 > 0.5) {
        leap_jump = 1.0;
    } else if (samples[upper_index].dut1 - samples[lower_index].dut1 < -0.5) {
        leap_jump = -1.0;
    }
    result.dut1dot =
        (samples[upper_index].dut1 - leap_jump - samples[lower_index].dut1) / 86400.0;
    if (clamped_index >= 0) {
        return result; // clamped: endpoint values + derivative
    }
    const double fraction = (mjd - samples[lower_index].mjd)
                            / (samples[upper_index].mjd - samples[lower_index].mjd);
    result.xp = samples[lower_index].xp
                + fraction * (samples[upper_index].xp - samples[lower_index].xp);
    result.yp = samples[lower_index].yp
                + fraction * (samples[upper_index].yp - samples[lower_index].yp);
    result.dut1 =
        samples[lower_index].dut1
        + fraction * (samples[upper_index].dut1 - leap_jump - samples[lower_index].dut1);
    return result;
}

SiteCoordinates compute_site_coordinates(const Observatory& obs,
                                         long_double tt_mjd,
                                         long_double utc_mjd,
                                         const std::string& eop_file)
{
    // get_obsCoord.C get_obsCoord_IAU2000B, line for line.
    double zenith_itrs[3] = {
        obs.height_grs80 * std::cos(obs.longitude_grs80) * std::cos(obs.latitude_grs80),
        obs.height_grs80 * std::sin(obs.longitude_grs80) * std::cos(obs.latitude_grs80),
        obs.height_grs80 * std::sin(obs.latitude_grs80)
    };

    const EarthOrientation eop = get_eop(static_cast<double>(utc_mjd), eop_file);
    const long_double ut1_jd = utc_mjd + eop.dut1 / 86400.0L + 2400000.5L;
    const long_double tt_jd = tt_mjd + 2400000.5L;
    // Two-part Julian dates (day number + fraction) for SOFA.
    const double tt_day = static_cast<double>(static_cast<int>(tt_jd));
    const double tt_frac = static_cast<double>(tt_jd) - tt_day;
    const double ut1_day = static_cast<double>(static_cast<int>(ut1_jd));
    const double ut1_frac = static_cast<double>(ut1_jd) - ut1_day;

    // State in ITRS: position (m) and velocity (m/s).
    double itrs_state[2][3] = {};
    double crs_state[2][3] = {};
    double site_position_itrs[3] = { obs.x, obs.y, obs.z };
    iauCp(site_position_itrs, itrs_state[0]);

    // Earth angular velocity vector in ITRS: spin pole (from the polar
    // motion matrix) times the Earth rotation rate.
    double polar_motion[3][3];
    const double tio_locator = 0.0;
    iauPom00(eop.xp, eop.yp, tio_locator, polar_motion);
    double north_pole_itrs[3] = { 0.0, 0.0, 1.0 };
    double spin_pole_itrs[3];
    iauRxp(polar_motion, north_pole_itrs, spin_pole_itrs);
    const double earth_rotation_rate =
        2.0 * M_PI * 1.00273781191135448 * (1.0 + eop.dut1dot) / 86400.0;
    double angular_velocity_itrs[3];
    iauSxp(earth_rotation_rate, spin_pole_itrs, angular_velocity_itrs);
    iauPxp(angular_velocity_itrs, itrs_state[0], itrs_state[1]);

    // Celestial-to-terrestrial rotation matrix (IAU 2000B).
    double celestial_to_terrestrial[3][3];
    iauC2t00b(tt_day,
              tt_frac,
              ut1_day,
              ut1_frac,
              eop.xp,
              eop.yp,
              celestial_to_terrestrial);

    // ITRS -> CRS with the transpose of the c2t matrix.
    iauTrxpv(celestial_to_terrestrial, itrs_state, crs_state);
    double zenith_crs[3];
    iauTrxp(celestial_to_terrestrial, zenith_itrs, zenith_crs);

    SiteCoordinates result;
    const double inverse_c = 1.0 / static_cast<double>(kSpeedOfLight);
    iauSxp(inverse_c, crs_state[0], result.observatory_earth);
    iauSxp(inverse_c, crs_state[1], result.site_velocity);
    iauCp(zenith_crs, result.zenith);
    return result;
}

} // namespace phametron
