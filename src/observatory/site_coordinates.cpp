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
#include "phametron/core/runtime_data.hpp"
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
    const std::string data_root = runtime_data_root();
    if (data_root.empty()) {
        PHAMETRON_THROW(FileNotFound,
                        "PHAMETRON environment path is not set "
                        "(needed for the EOP file)");
    }
    const std::string path = data_root + "/" + eop_file;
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

// ---------------------------------------------------------------------------
// Legacy TEMPO T2C path — get_obsCoord.C (non-IAU2000B branch), tai2ut1.C
// ut1red, and lmst/get_precessionMatrix. All double arithmetic verbatim.
// ---------------------------------------------------------------------------

namespace {

constexpr double kOblqDeg = 23.4458333333333333; // tempo2.h OBLQ

/// tempo2Util.C fortran_mod: a - (int)(a/p)*p (truncation toward zero).
double tempo_fortran_mod(double a, double p) { return a - static_cast<int>(a / p) * p; }

/// get_obsCoord.C lmst: local mean sidereal time as a fraction of a day.
double tempo_lmst(double mjd, double olong, double* tsid_der)
{
    const double a = 24110.54841;
    const double b = 8640184.812866;
    const double c = 0.093104;
    const double d = -6.2e-6;
    const int nmjdu1 = static_cast<int>(mjd);
    const double fmjdu1 = mjd - nmjdu1;
    const double tu0 = (static_cast<double>(nmjdu1 - 51545) + 0.5) / 3.6525e4;
    const double dtu = fmjdu1 / 3.6525e4;
    const double tu = tu0 + dtu;
    const double gmst0 = (a + tu0 * (b + tu0 * (c + tu0 * d))) / 86400.0;
    const double seconds_per_jc = 86400.0 * 36525.0;
    const double bprime = 1.0 + b / seconds_per_jc;
    const double cprime = 2.0 * c / seconds_per_jc;
    const double dprime = 3.0 * d / seconds_per_jc;
    const double sdd = bprime + tu * (cprime + tu * dprime);
    const double gst = gmst0
                       + dtu
                             * (seconds_per_jc + b + c * (tu + tu0)
                                + d * (tu * tu + tu * tu0 + tu0 * tu0))
                             / 86400.0;
    double xlst = gst - olong / 360.0;
    xlst = tempo_fortran_mod(xlst, 1.0);
    if (xlst < 0.0) {
        xlst = xlst + 1.0;
    }
    *tsid_der = sdd;
    return xlst;
}

/// get_obsCoord.C get_precessionMatrix: precession + nutation matrix.
void tempo_precession_matrix(double prn[3][3], double mjd, double delp, double dele)
{
    const double par_zeta[3] = { 2306.2181, 0.30188, 0.017998 };
    const double par_z[3] = { 2306.2181, 1.09468, 0.018203 };
    const double par_theta[3] = { 2004.3109, -0.42665, -0.041833 };
    const double seconds_per_rad = 3600.0 * 180.0 / M_PI;

    const double t = (mjd - 51544.5) / 36525.0;
    const double zeta =
        t * (par_zeta[0] + t * (par_zeta[1] + t * par_zeta[2])) / seconds_per_rad;
    const double z = t * (par_z[0] + t * (par_z[1] + t * par_z[2])) / seconds_per_rad;
    const double theta =
        t * (par_theta[0] + t * (par_theta[1] + t * par_theta[2])) / seconds_per_rad;

    const double czeta = std::cos(zeta);
    const double szeta = std::sin(zeta);
    const double cz = std::cos(z);
    const double sz = std::sin(z);
    const double ctheta = std::cos(theta);
    const double stheta = std::sin(theta);

    double prc[3][3];
    prc[0][0] = czeta * ctheta * cz - szeta * sz;
    prc[1][0] = czeta * ctheta * sz + szeta * cz;
    prc[2][0] = czeta * stheta;
    prc[0][1] = -szeta * ctheta * cz - czeta * sz;
    prc[1][1] = -szeta * ctheta * sz + czeta * cz;
    prc[2][1] = -szeta * stheta;
    prc[0][2] = -stheta * cz;
    prc[1][2] = -stheta * sz;
    prc[2][2] = ctheta;

    const double eps = kOblqDeg * M_PI / 180.0;
    const double ceps = std::cos(eps);
    const double seps = std::sin(eps);

    double nut[3][3];
    nut[0][0] = 1.0;
    nut[0][1] = -delp * ceps;
    nut[0][2] = -delp * seps;
    nut[1][0] = -nut[0][1];
    nut[1][1] = 1.0;
    nut[1][2] = -dele;
    nut[2][0] = -nut[0][2];
    nut[2][1] = -nut[1][2];
    nut[2][2] = 1.0;

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            prn[j][i] =
                nut[i][0] * prc[0][j] + nut[i][1] * prc[1][j] + nut[i][2] * prc[2][j];
        }
    }
}

struct Ut1Table {
    bool loaded = false;
    double mjd1 = 0;
    double mjd2 = 0;
    std::vector<int> mjd_val;
    std::vector<int> entry;
    int count = 0;
    int count2 = 0;
};

const Ut1Table& ut1_table()
{
    static Ut1Table table;
    static std::mutex mutex;
    static bool initialized = false;
    std::lock_guard<std::mutex> lock(mutex);
    if (initialized) {
        return table;
    }
    const std::string data_root = runtime_data_root();
    if (data_root.empty()) {
        PHAMETRON_THROW(FileNotFound,
                        "PHAMETRON environment path is not set "
                        "(needed for clock/ut1.dat)");
    }
    const std::string path = data_root + "/clock/ut1.dat";
    std::FILE* file = std::fopen(path.c_str(), "r");
    if (file == nullptr) {
        PHAMETRON_THROW(FileNotFound, "Could not open UT1 file: {}", path);
    }
    // tai2ut1.C ut1red: two header lines, then 5-day rows of 6 values
    // (truncated at column 57). Zero entries terminate the row scan.
    char line[1000];
    if (std::fgets(line, sizeof(line), file) == nullptr
        || std::fgets(line, sizeof(line), file) == nullptr) {
        std::fclose(file);
        PHAMETRON_THROW(ClockFileError, "UT1 file '{}' has no header", path);
    }
    int nread = 1;
    while (nread == 1 && std::fgets(line, sizeof(line), file) != nullptr) {
        line[57] = '\0';
        int mjd_val = 0;
        int values[6] = { 0, 0, 0, 0, 0, 0 };
        nread = std::sscanf(line,
                            "%d %d %d %d %d %d %d",
                            &mjd_val,
                            &values[0],
                            &values[1],
                            &values[2],
                            &values[3],
                            &values[4],
                            &values[5]);
        if (nread > 1) {
            table.mjd_val.push_back(mjd_val);
            for (int i = 0; i < 6; ++i) {
                table.entry.push_back(0);
            }
            for (int i = 0; i < nread - 1 && i < 6; ++i) {
                table.entry[static_cast<std::size_t>(table.count2 + i)] = values[i];
            }
            table.count++;
            for (int i = 0; i < nread - 1; ++i) {
                const std::size_t idx = static_cast<std::size_t>(table.count2);
                if (idx < table.entry.size() && table.entry[idx] != 0) {
                    table.count2++;
                } else {
                    nread = -1;
                }
            }
            if (nread > 0) {
                nread = 1;
            }
        } else {
            nread = -1;
        }
        if (table.count > 999) {
            std::fclose(file);
            PHAMETRON_THROW(ClockFileError,
                            "ERROR: Too many lines in ut1 file '{}'",
                            path);
        }
    }
    std::fclose(file);
    if (table.count < 2) {
        PHAMETRON_THROW(ClockFileError, "UT1 file '{}' has too few rows", path);
    }
    constexpr int kIntervalDays = 5;
    table.mjd1 = table.mjd_val[0] + kIntervalDays;
    table.mjd2 = table.mjd_val[static_cast<std::size_t>(table.count) - 1] - kIntervalDays;
    table.loaded = true;
    initialized = true;
    return table;
}

} // namespace

double ut1_red(double mjd)
{
    const Ut1Table& table = ut1_table();
    constexpr double kUnits = 1.0e-4;
    constexpr int kIntervalDays = 5;
    double ut1 = 0.0;
    if (mjd > table.mjd1 && mjd < table.mjd2) {
        double t = (mjd - table.mjd1) / kIntervalDays;
        const int it = static_cast<int>(t);
        t = t - it;
        const double s = 1.0 - t;
        double tab[4];
        for (int i = 0; i < 4; ++i) {
            const int j = it + i;
            tab[i] = static_cast<double>(table.entry[static_cast<std::size_t>(j)]);
        }
        double y1[2];
        double y2[2];
        for (int i = 0; i < 2; ++i) {
            const int nr = i + 1;
            const double f2 = 1.0 / 6.0 * (tab[nr + 1] + tab[nr - 1]);
            y1[i] = 4.0 / 3.0 * tab[nr] - f2;
            y2[i] = -1.0 / 3.0 * tab[nr] + f2;
        }
        ut1 = (t * (y1[1] + t * t * y2[1]) + s * (y1[0] + s * s * y2[0])) * kUnits;
    } else {
        if (mjd <= table.mjd1) {
            ut1 = table.entry[0] * kUnits;
        } else {
            ut1 = table.entry[static_cast<std::size_t>(table.count2 - 1)] * kUnits;
        }
    }
    return -ut1;
}

SiteCoordinates compute_site_coordinates_tempo(const Observatory& obs,
                                               double mjd_ut1,
                                               double nutation_longitude,
                                               double nutation_obliquity)
{
    // get_obsCoord.C:391-448, the else branch of T2C_IAU2000B.
    const double erad = std::sqrt(obs.x * obs.x + obs.y * obs.y + obs.z * obs.z);
    const double hlt = std::asin(obs.z / erad);
    const double alng = std::atan2(-obs.y, obs.x);
    const double hrd = erad / (2.99792458e8 * 499.004786);
    const double site_coord0 = hrd * std::cos(hlt) * 499.004786;
    const double site_coord1 = site_coord0 * std::tan(hlt);
    const double site_coord2 = alng;

    // Nutation of longitude in the precession/nutation matrix (OBLQ).
    const double toblq = (mjd_ut1 + 2400000.5 - 2451545.0) / 36525.0;
    const double oblq =
        (((1.813e-3 * toblq - 5.9e-4) * toblq - 4.6815e1) * toblq + 84381.448) / 3600.0;
    const double pc =
        std::cos(oblq * M_PI / 180.0 + nutation_obliquity) * nutation_longitude;

    double sdd = 0.0;
    double tsid = tempo_lmst(mjd_ut1, 0.0, &sdd);
    tsid *= 2.0 * M_PI;
    const double ph = tsid + pc - site_coord2;
    const double eeq[3] = { site_coord0 * std::cos(ph),
                            site_coord0 * std::sin(ph),
                            site_coord1 };

    double prn[3][3];
    tempo_precession_matrix(prn, mjd_ut1, nutation_longitude, nutation_obliquity);

    SiteCoordinates result;
    for (int j = 0; j < 3; ++j) {
        result.observatory_earth[j] =
            prn[j][0] * eeq[0] + prn[j][1] * eeq[1] + prn[j][2] * eeq[2];
    }
    // Site velocity with respect to the geocentre (1950.0 frame).
    const double speed = 2.0 * M_PI * site_coord0 / (86400.0 / 1.00273);
    double sitera = 0.0;
    if (speed > 1.0e-10) {
        sitera = std::atan2(result.observatory_earth[1], result.observatory_earth[0]);
    }
    result.site_velocity[0] = -std::sin(sitera) * speed;
    result.site_velocity[1] = std::cos(sitera) * speed;
    result.site_velocity[2] = 0.0;
    // zenith stays zero (get_obsCoord.C sets it only in the IAU branch).
    return result;
}

} // namespace phametron
