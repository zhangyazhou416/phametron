// Xiaopeng You / Bill Coles / George Hobbs solar-wind model — faithful
// port of TEMPO2 sw_delay.C (solarWindModel + mcl2, elsun2, calcRotN,
// mjd2date, convertEcliptic, findAngle, readCurrentSheet, amod).
//
// Selected by par `SWM 1` (readParfile.C:199-200; default swm = 0 = the
// spherical NE_SW model). The model integrates the solar-wind density along
// the line of sight in 5-degree steps (fast 2.5 / slow 10 cm^-3 depending on
// the angular distance to the nearest current-sheet point read from
// $PHAMETRON/solarWindModel/CS<rotation>.txt) and returns the line-of-sight
// DM_sun in pc/cm^3, which dm_delays.C converts to tdis2.
//
// NB: the shipped TEMPO2 runtime tree contains CT*.dat files, not the
// CS*.txt tables this code reads — the reference itself exits with
// "Unable to open file ..." on SWM 1 with the shipped data; this port
// throws FileNotFound identically.

#include "phametron/model/solar_system.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

constexpr int kMaxCurrent = 500;
constexpr int kLineOfSight = 36;

// sw_delay.C amod: a - (int)(a/p)*p; p == 0 -> 0.
double amod(double a, double p)
{
    if (p == 0) {
        return 0;
    }
    return a - static_cast<int>(a / p) * p;
}

double findAngle(double lon1, double lat1, double lon2, double lat2)
{
    // Haversine formula, sw_delay.C findAngle.
    const double dlon = (lon2 - lon1);
    const double dlat = (lat2 - lat1);
    const double a =
        std::pow(std::sin(dlat / 2.0), 2)
        + std::cos(lat1) * std::cos(lat2) * std::pow(std::sin(dlon / 2.0), 2);
    double c;
    if (a == 1) {
        c = M_PI;
    } else {
        c = 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a));
    }
    return c;
}

// sw_delay.C readCurrentSheet: whitespace-separated lon lat pairs (float
// values in the reference); returns the number read (max 500).
int readCurrentSheet(const std::string& fname,
                     std::vector<float>& currentLon,
                     std::vector<float>& currentLat)
{
    std::ifstream in(fname);
    if (!in) {
        PHAMETRON_LOG_WARN("model.solarwind", "Unable to open file {}", fname);
        PHAMETRON_THROW(FileNotFound, "Unable to open file {}", fname);
    }
    currentLon.clear();
    currentLat.clear();
    float lon = 0.0f;
    float lat = 0.0f;
    while (static_cast<int>(currentLon.size()) < kMaxCurrent && (in >> lon >> lat)) {
        currentLon.push_back(lon);
        currentLat.push_back(lat);
    }
    return static_cast<int>(currentLon.size());
}

// sw_delay.C elsun2: sidereal time and position of the sun (good for
// 1901..2099; only the last two digits of the year are used, 1900 is
// suppressed — accuracy 0.006 degree). Returns the ecliptic longitude of
// the sun in radians; outputs gst (degrees), sra, sdec (radians).
double elsun2(int iyr, int iday, double secs, double* gst, double* sra, double* sdec)
{
    if (iyr < 1 || iyr > 199) {
        PHAMETRON_LOG_WARN("model.solarwind", "ERROR in elsun2");
        PHAMETRON_THROW(InvalidArgument, "ERROR in elsun2");
    }
    const double rad = 57.29578;
    const double fday = static_cast<double>(static_cast<float>(secs)) / 86400.0;
    const int idd = 365 * iyr + (iyr - 1) / 4 + iday;
    const double dj = idd + fday - 0.5;
    const double t = dj / 36525.0;
    const double vl = amod(279.696678 + 0.9856473354 * dj, 360.0);
    *gst = amod(279.690983 + 0.9856473354 * dj + 360. * fday + 180., 360.);
    const double g = amod(358.475845 + 0.985600267 * dj, 360.0) / rad;
    const double elsun =
        vl + (1.91946 - 0.004789 * t) * std::sin(g) + 0.020094 * std::sin(2. * g);
    const double obliq = (23.45229 - 0.0130125 * t) / rad;
    const double slp = (elsun - 0.005686) / rad;
    const double sind = std::sin(obliq) * std::sin(slp);
    const double cosd = std::sqrt(1. - sind * sind);
    *sdec = rad * std::atan(sind / cosd);
    const double cot = std::cos(obliq) / std::sin(obliq);
    *sra = 180. - rad * std::atan2(sind / cosd * cot, -std::cos(slp) / cosd);
    const double elsun2_value = elsun / rad;
    *sdec = *sdec / rad;
    *sra = *sra / rad;
    return elsun2_value;
}

// sw_delay.C calcRotN.
void calcRotN(double crlne, double rote, int* irot1, int* irot2, double* bcrlon)
{
    *bcrlon = static_cast<double>(static_cast<int>((0.5 + crlne * 180.0 / M_PI)) + 180.0);
    if (crlne <= M_PI) {
        *irot1 = static_cast<int>(rote);
        *irot2 = static_cast<int>(rote) + 1;
    } else {
        *irot1 = static_cast<int>(rote) - 1;
        *irot2 = static_cast<int>(rote);
        if (*bcrlon > 360.0) {
            *bcrlon = *bcrlon - 360.0;
        }
    }
}

// sw_delay.C mjd2date: MJD (int days) to year-1900, year, month, day and
// day-of-year.
void mjd2date(int mjd, int* iyr, int* yy, int* mm, int* dd, int* iday)
{
    const int y1 = static_cast<int>((static_cast<double>(mjd) - 15078.2) / 365.25);
    const int m1 = static_cast<int>((static_cast<double>(mjd) - 14956.1
                                     - static_cast<int>(static_cast<double>(y1) * 365.25))
                                    / 30.6001);
    *dd = mjd - 14956 - static_cast<int>(static_cast<double>(y1) * 365.25)
          - static_cast<int>(static_cast<double>(m1) * 30.6001);
    int k = 0;
    if (m1 == 14 || m1 == 15) {
        k = 1;
    }
    *mm = m1 - 1 - k * 12;
    *iyr = y1 + k;
    *yy = *iyr + 1900;
    const bool leap = ((*yy % 4 == 0 && *yy % 100 != 0) || *yy % 400 == 0);
    if (leap) {
        if (*mm == 1)
            *iday = (*dd);
        else if (*mm == 2)
            *iday = 31 + (*dd);
        else if (*mm == 3)
            *iday = 60 + (*dd);
        else if (*mm == 4)
            *iday = 91 + (*dd);
        else if (*mm == 5)
            *iday = 121 + (*dd);
        else if (*mm == 6)
            *iday = 152 + (*dd);
        else if (*mm == 7)
            *iday = 182 + (*dd);
        else if (*mm == 8)
            *iday = 213 + (*dd);
        else if (*mm == 9)
            *iday = 244 + (*dd);
        else if (*mm == 10)
            *iday = 274 + (*dd);
        else if (*mm == 11)
            *iday = 305 + (*dd);
        else if (*mm == 12)
            *iday = 335 + (*dd);
        else
            PHAMETRON_LOG_WARN("model.solarwind", "date error");
    } else {
        if (*mm == 1)
            *iday = (*dd);
        else if (*mm == 2)
            *iday = 31 + (*dd);
        else if (*mm == 3)
            *iday = 59 + (*dd);
        else if (*mm == 4)
            *iday = 90 + (*dd);
        else if (*mm == 5)
            *iday = 120 + (*dd);
        else if (*mm == 6)
            *iday = 151 + (*dd);
        else if (*mm == 7)
            *iday = 181 + (*dd);
        else if (*mm == 8)
            *iday = 212 + (*dd);
        else if (*mm == 9)
            *iday = 243 + (*dd);
        else if (*mm == 10)
            *iday = 273 + (*dd);
        else if (*mm == 11)
            *iday = 304 + (*dd);
        else if (*mm == 12)
            *iday = 334 + (*dd);
        else
            PHAMETRON_LOG_WARN("model.solarwind", "date error");
    }
}

// sw_delay.C convertEcliptic: equatorial (ra, dec) to ecliptic (elong,
// elat) using the model's own obliquity 23.439292 degrees.
void convertEcliptic(double raj, double decj, double* elong, double* elat)
{
    const double deg2rad = M_PI / 180.0;
    const double epsilon = 23.439292 * deg2rad;
    const double sinb = std::sin(decj) * std::cos(epsilon)
                        - std::cos(decj) * std::sin(epsilon) * std::sin(raj);
    const double beta = std::asin(sinb);
    const double y =
        std::sin(raj) * std::cos(epsilon) + std::tan(decj) * std::sin(epsilon);
    const double x = std::cos(raj);
    const double lambdap = std::atan2(y, x);
    double lambda;
    if (lambdap < 0)
        lambda = lambdap + 2 * M_PI;
    else
        lambda = lambdap;
    *elong = lambda;
    *elat = beta;
}

// sw_delay.C mcl2: the Coles line-of-sight geometry (mcl2.f port).
// Converts the pulsar ecliptic direction to a set of 36 points along the
// line of sight (from −88 degrees to the Earth), each with heliographic
// latitude helat[], Carrington longitude crlon[] and solar rotation number
// rots[]; outputs the sub-Earth point (helate, crlne, rote) and the
// elongation.
void mcl2(double eclon,
          double eclat,
          int iyr,
          int iday,
          double secs,
          double vel,
          double helat[kLineOfSight],
          double crlon[kLineOfSight],
          double rots[kLineOfSight],
          double* helate,
          double* crlne,
          double* rote,
          double* elong,
          double* beta,
          double* dlon,
          double* delng,
          int* nLineOfSight)
{
    int last = 0;

    const double rad2deg = 180.0 / M_PI;
    const double zlonan = 1.28573 + 7.89327 * (iyr + iday / 365. + 50.) / 32400.;
    const double zkl = std::cos(eclat);
    double gs = 0.0, ra = 0.0, de = 0.0;
    // ya = ecliptic longitude of the sun
    const double ya = elsun2(iyr, iday, secs, &gs, &ra, &de);
    // cl = distance from Earth to the point P of closest approach
    double cl = std::cos(ya - eclon) * zkl;
    const double dp = std::sqrt(1.0 - cl * cl);
    // elong is the true elongation in rad
    *elong = std::atan2(dp, cl);

    // Points along the line of sight: from -88 deg to the Earth in 5 deg steps.
    int lp = 0;
    const double cl0 = cl;
    const double inc = 5.0 / rad2deg;
    double theta = M_PI / 2.0 - inc;
    cl = cl0 + dp * std::tan(theta);
    int finished = 0;
    do {
        const double clan = std::cos(zlonan);
        const double slan = std::sin(zlonan);

        // x is a rotation matrix (converts ecliptic at to heliographic rest
        // coordinates): b0 = 7.25 deg tilt of the sun's spin axis.
        double x[3][3];
        x[0][0] = clan;
        x[0][1] = slan;
        x[0][2] = 0.0;
        x[1][0] = -0.9920049497 * slan;
        x[1][1] = 0.9920049497 * clan;
        x[1][2] = 0.1262; // sin(b0)
        x[2][0] = 0.1261989691 * slan;
        x[2][1] = -0.1261989691 * clan;
        x[2][2] = 0.9920; // cos(b0)

        const double sl = std::sqrt((1.0 - cl0 * cl0) + (std::pow(cl0 - cl, 2)));
        // sl = distance from the sun to the point P
        const double snx = -std::cos(ya);
        const double sny = -std::sin(ya);
        // a is a unit vector from the earth to the source (ecliptic).
        double a[3];
        a[0] = std::cos(eclon) * zkl;
        a[1] = std::sin(eclon) * zkl;
        a[2] = std::sin(eclat);

        // b = ecliptic coordinates of the point of closest approach,
        // with the sun as the origin.
        double b[3];
        b[0] = a[0] * cl + snx;
        b[1] = a[1] * cl + sny;
        b[2] = a[2] * cl;

        if (lp > 35) {
            PHAMETRON_LOG_WARN("model.solarwind", "ERROR: lp cannot be {}", lp);
            PHAMETRON_THROW(NumericalError, "ERROR: lp cannot be 36");
        }

        // c is a unit vector pointing from the earth to the source in
        // heliographic coordinates.
        double c[3];
        for (int i = 0; i < 3; ++i) {
            c[i] = 0.0;
            for (int j = 0; j < 3; ++j) {
                c[i] += x[i][j] * a[j];
            }
        }

        // beta is the latitude of the source above the equatorial plane as
        // viewed from earth in heliographic coordinates.
        *beta = std::atan2(c[2], std::sqrt(c[0] * c[0] + c[1] * c[1]));

        // a is now the heliographic coordinates of the point of closest
        // approach.
        for (int i = 0; i < 3; ++i) {
            a[i] = 0.0;
            for (int j = 0; j < 3; ++j) {
                a[i] = a[i] + x[i][j] * b[j];
            }
        }

        // helat = heliographic latitude of point P
        helat[lp] = std::atan2(a[2], std::sqrt(a[0] * a[0] + a[1] * a[1]));

        // b are now the heliographic coordinates of the earth.
        b[0] = x[0][0] * snx + x[0][1] * sny;
        b[1] = x[1][0] * snx + x[1][1] * sny;
        b[2] = x[2][0] * snx + x[2][1] * sny;
        const double b1b2 = std::sqrt(b[0] * b[0] + b[1] * b[1]);

        // heliographic latitude of the earth at the time of observation
        *helate = std::atan2(b[2], b1b2);
        double cep =
            ((-b[0] * c[0] - b[1] * c[1]) / b1b2) / std::sqrt(c[0] * c[0] + c[1] * c[1]);
        if (cep > 1) {
            cep = 1;
        }
        // the equatorial projection of the elongation
        *delng = std::atan2(std::sqrt(1. - cep * cep), cep);
        double blp = std::atan2(a[1], a[0]);
        if (blp < 0) {
            blp += 2.0 * M_PI;
        }
        double ble = std::atan2(b[1], b[0]);
        if (ble < 0) {
            ble += 2.0 * M_PI;
        }

        // propagation time from the sun to the scattering point
        const double zlagtm = 1.496e8 * sl / 3600.0 / vel;
        const int ileap = (iyr - 69) / 4; // CHECK THIS
        // hours elapsed since the reference date: Dec 7th 1969, UT 14.77 h.
        const double zhr =
            24. * ((iyr - 69) * 365. + ileap + iday - 341.0) + secs / 3600. - 14.77;

        const double zle1 = 228.42 - zhr / 1.81835;
        const double zle2 = 228.42 - zhr / 1.692002 + ble * rad2deg;
        *crlne = 360. + amod(zle2, 360.);
        if (*crlne >= 360.0) {
            *crlne = amod(*crlne, 360.0);
        }

        const double rote1 = 1556. - zle1 / 360.0;
        const double rote2 = 1556. - zle2 / 360.0;
        *rote = static_cast<int>(rote1) + (rote2 - static_cast<int>(rote2));
        if (rote1 - *rote > (4.0 / 360.0)) {
            *rote = *rote + 1;
        }
        if (rote1 - *rote < (-4.0 / 360.0)) {
            *rote = *rote - 1;
        }

        // heliographic longitude difference between the earth and P (rad).
        *dlon = blp - ble;
        // 1.692002 is the hours per degree in the fixed heliographic frame.
        const double delcrl = zlagtm / 1.692002 + (*dlon) * rad2deg;
        const double zlpp = zle2 + delcrl;

        crlon[lp] = 360.0 + amod(zlpp, 360.0);
        if (crlon[lp] >= 360.0) {
            crlon[lp] = amod(crlon[lp], 360.0);
        }

        if (crlon[lp] >= *crlne) {
            rots[lp] = static_cast<int>(*rote) + (1.0 - crlon[lp] / 360.0);
        } else {
            rots[lp] = static_cast<int>(*rote) - (crlon[lp] / 360.0);
            if (crlon[lp] / 360.0 < 0.01) {
                rots[lp] = static_cast<int>(*rote) - 0.01;
            }
        }
        crlon[lp] = crlon[lp] / rad2deg;
        *crlne = *crlne / rad2deg;

        theta = theta - inc;
        cl = cl0 + dp * std::tan(theta);

        if (last) {
            finished = 1;
        }
        if (cl < 0.0) {
            cl = 0.0;
            last = 1;
        }
        lp++;
    } while (finished == 0);
    *nLineOfSight = lp;

    for (int i = lp; i < kLineOfSight; ++i) {
        helat[i] = helat[lp - 1];
        crlon[i] = crlon[lp - 1];
        rots[i] = rots[lp - 1];
    }
}

} // namespace

double solar_wind_model(const TimingModel& model, const ToaInput& toa)
{
    const double deg2rad = M_PI / 180.0;
    const double angleFastSlow = 20; // separator between fast and slow winds
    const double fast_ne = 2.5;
    const double slow_ne = 10;

    // Ecliptic direction of the pulsar: phametron stores RAJ/DECJ in the
    // equatorial frame (ELONG/ELAT are converted at read time), so the
    // ecliptic coordinates come from convertEcliptic like the reference's
    // non-ecliptic branch.
    const double raj = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double decj = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    double eclon = 0.0;
    double eclat = 0.0;
    convertEcliptic(raj, decj, &eclon, &eclat);

    const long_double mjd = toa.site_arrival_time.days;
    int iyr = 0, yy = 0, mm = 0, dd = 0, iday = 0;
    mjd2date(static_cast<int>(mjd), &iyr, &yy, &mm, &dd, &iday);
    const double secs = static_cast<double>(
        (mjd - static_cast<long_double>(static_cast<int>(mjd))) * 86400.0L);
    const double vel = 400;

    double helat[kLineOfSight];
    double crlon[kLineOfSight];
    double rots[kLineOfSight];
    double helate = 0, crlne = 0, rote = 0, elong = 0, beta = 0, dlon = 0, delng = 0;
    int nLineOfSight = 0;
    mcl2(eclon,
         eclat,
         iyr,
         iday,
         secs,
         vel,
         helat,
         crlon,
         rots,
         &helate,
         &crlne,
         &rote,
         &elong,
         &beta,
         &dlon,
         &delng,
         &nLineOfSight);

    int irot1 = 0, irot2 = 0;
    double bcrlon = 0;
    calcRotN(crlne, rote, &irot1, &irot2, &bcrlon);
    PHAMETRON_LOG_DEBUG("model.solarwind",
                        "rotN output = {} {} {}",
                        irot1,
                        irot2,
                        bcrlon);

    // Integrate along the line-of-sight track against the current-sheet
    // files CS<rotation>.txt (fast/slow wind split at 20 degrees).
    const std::string root = runtime_data_root();
    double integral = 0;
    int nFast = 0;
    int nSlow = 0;
    std::vector<float> currentLon;
    std::vector<float> currentLat;
    for (int i = 0; i < nLineOfSight; ++i) {
        const int fileNum = static_cast<int>(rots[i]);
        char fname[1024];
        std::snprintf(fname,
                      sizeof(fname),
                      "%s/solarWindModel/CS%d.txt",
                      root.c_str(),
                      fileNum);
        const int nCurrent = readCurrentSheet(fname, currentLon, currentLat);
        if (nCurrent <= 0) {
            continue;
        }
        double closestAngle = findAngle(crlon[i],
                                        helat[i],
                                        currentLon[0] * deg2rad,
                                        currentLat[0] * deg2rad)
                              / deg2rad;
        for (int j = 1; j < nCurrent; ++j) {
            const double angle =
                findAngle(crlon[i],
                          helat[i],
                          currentLon[static_cast<std::size_t>(j)] * deg2rad,
                          currentLat[static_cast<std::size_t>(j)] * deg2rad)
                / deg2rad;
            if (angle < closestAngle) {
                closestAngle = angle;
            }
        }
        if (closestAngle < angleFastSlow) {
            integral += slow_ne;
            nSlow++;
        } else {
            integral += fast_ne;
            nFast++;
        }
    }
    const double dm_sun = integral * 5 * (M_PI / 180) * 4.85e-6 / std::sin(elong);
    PHAMETRON_LOG_DEBUG("model.solarwind",
                        "Integral = {:.5g} {} {} {} {} {} {}",
                        static_cast<double>(mjd),
                        integral,
                        dm_sun,
                        nSlow,
                        nFast,
                        elong,
                        elong / deg2rad);
    return dm_sun;
}

} // namespace phametron
