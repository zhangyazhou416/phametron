#pragma once

// Tropospheric delay — port of TEMPO2 tropo.C (NMF mapping functions,
// hydrostatic zenith delay from surface pressure, wet zenith delay from the
// $TEMPO2/atmosphere/*.zwd tables; pressures from *.sap).
//
//   source_elevation = asin(dot(zenith, source_direction) / height)
//   zhd   = 0.02268 * pressure / (c * (1 - 0.00266 cos(lat) - 2.8e-7 h))
//   delay = zhd * NMF_hydrostatic(utc_mjd, lat, h, elev)
//         + zwd * NMF_wet(lat, elev)
//
// The meteorological tables ($TEMPO2/atmosphere/<site>.<ext>) only cover
// the epochs they were shipped with; outside the range TEMPO2 falls back to
// the standard pressure 101.325 kPa and zero wet delay (tropo.C).

#include <string>

namespace phametron {

struct TroposphereInput {
    std::string site_name;                    ///< observatory long name (COE check)
    std::string site_code;                    ///< observatory code (met-table lookup)
    double latitude_rad = 0;                  ///< GRS80 geodetic latitude
    double height_m = 0;                      ///< GRS80 geodetic height (m)
    double sat_mjd = 0;                       ///< SAT (MJD) — met-table epoch
    double utc_mjd = 0;                       ///< sat + correction(site -> UTC) (MJD)
    const double* zenith_crs = nullptr;       ///< CRS zenith vector
    const double* source_direction = nullptr; ///< unit vector of the pulsar
};

/// Tropospheric delay in seconds (0 for the geocentre / missing data as
/// TEMPO2 handles it). Throws FileNotFound when $TEMPO2 is unset and the
/// table directory cannot be read.
double compute_tropospheric_delay(const TroposphereInput& input);

} // namespace phametron
