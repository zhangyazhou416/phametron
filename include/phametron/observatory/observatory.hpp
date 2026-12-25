#pragma once

// Observatory table — port of TEMPO2 observatory.C reading of
// `$TEMPO2/observatory/observatories.dat`:
//
//   x y z name code [clock_name]
//
// Columns 1-3 are ITRF geocentric coordinates in metres; when the clock name
// column is absent it defaults to "UTC(<code>)" (TEMPO2's convention).
// The GRS80 geodetic coordinates (height/latitude/longitude) are derived
// with TEMPO2's ITRF_to_GRS80 (Vermeille 2004) and feed the site-coordinate
// transform and the troposphere.
//
// Site coordinates (get_obsCoord.C / get_obsCoord_IAU2000B port):
//   -observatory_earth : ITRF site vector rotated to the celestial frame
//                        (light seconds), using EOP (eopc04 file:
//                        $TEMPO2/earth/eopc04_IAU2000.62-now) + SOFA
//                        iauC2t00b (IAU 2000B T2C method)
//   -site_velocity     : same rotation applied to the site velocity from
//                        Earth rotation (light seconds per second)
//   -zenith            : unit vector towards the local zenith (celestial)

#include "phametron/core/long_double.hpp"

#include <string>

namespace phametron {

struct Observatory {
    double x = 0, y = 0, z = 0; ///< ITRF geocentric position (metres)
    double height_grs80 = 0;    ///< geodetic height (m)
    double latitude_grs80 = 0;  ///< geodetic latitude (rad)
    double longitude_grs80 = 0; ///< geodetic longitude (rad, east +)
    std::string name;           ///< long name, e.g. "PARKES"
    std::string code;           ///< short code, e.g. "PKS" (the .tim site id)
    std::string clock_name;     ///< clock realization, e.g. "UTC(PKS)"
};

/// Per-TOA site coordinates in the celestial (CRS) frame — TEMPO2
/// observatory_earth / siteVel / zenith.
struct SiteCoordinates {
    double observatory_earth[3] = { 0, 0, 0 }; ///< light seconds
    double site_velocity[3] = { 0, 0, 0 };     ///< light seconds per second
    double zenith[3] = { 0, 0, 0 };            ///< unit vector
};

/// Look up an observatory by its .tim site code (case-insensitive).
/// Throws phametron::Error when the code is unknown or the table cannot be
/// read ($TEMPO2/observatory/observatories.dat).
const Observatory& lookup_observatory(const std::string& site_code);

/// Earth orientation parameters at one epoch (eop.C get_EOP).
struct EarthOrientation {
    double xp = 0;      ///< polar motion x (rad)
    double yp = 0;      ///< polar motion y (rad)
    double dut1 = 0;    ///< UT1 - UTC (s)
    double dut1dot = 0; ///< d(UT1-UTC)/dt (s per day)
};

/// Read (and interpolate) the EOP time series — port of eop.C load_EOP /
/// get_EOP. @param eop_file path relative to $TEMPO2 (default
/// "/earth/eopc04_IAU2000.62-now"). Exposed for tests.
EarthOrientation get_eop(double utc_mjd, const std::string& eop_file);

/// Site position/velocity/zenith in the celestial frame — port of
/// get_obsCoord.C get_obsCoord_IAU2000B (IAU 2000B T2C method).
/// @param tt_mjd  sat + getCorrectionTT (MJD)
/// @param utc_mjd sat + correction(site clock -> UTC) (MJD)
/// @param eop_file EOP time-series path relative to $TEMPO2
SiteCoordinates compute_site_coordinates(const Observatory& obs,
                                         long_double tt_mjd,
                                         long_double utc_mjd,
                                         const std::string& eop_file);

/// Legacy TEMPO T2C method — port of get_obsCoord.C's non-IAU2000B branch
/// (lmst + get_precessionMatrix + nutation, with correctionUT1 from
/// tai2ut1.C ut1red). @param mjd_ut1  SAT + correctionUT1/SECDAY (days);
/// @param nutation_longitude, nutation_obliquity  rad (obsn.nutations[0,1]).
/// The returned zenith stays zero (only the IAU path fills it).
SiteCoordinates compute_site_coordinates_tempo(const Observatory& obs,
                                               double mjd_ut1,
                                               double nutation_longitude,
                                               double nutation_obliquity);

/// tai2ut1.C ut1red: UT1-TAI (seconds) from $TEMPO2/clock/ut1.dat —
/// second-difference interpolation over the 5-day table (linear
/// extrapolation with the end values outside the table). Exposed for
/// tests.
double ut1_red(double mjd);

} // namespace phametron
