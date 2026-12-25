#pragma once

// Time ephemeris (TT-TDB periodic term) — port of TEMPO2 ifteph.C.
//
// Reads the Irwin & Fukushima (1999) time ephemeris file
// `$TEMPO2/ephemeris/TIMEEPH_short.te405` (binary Chebyshev records, the
// IF99 model selected by TIMEEPH IF99 — the TEMPO2 default). The FB90 model
// arrives later (rarely used).

#include "phametron/core/long_double.hpp"

#include <memory>
#include <string>

namespace phametron {

/// The IF99 time ephemeris. One instance per file; stateful (caches the
/// current Chebyshev record) but not thread-safe — like TEMPO2's ifte.
class TimeEphemeris
{
public:
    /// Open the named file (typically $TEMPO2/ephemeris/TIMEEPH_short.te405).
    /// Throws phametron::Error(EphemerisError) on failure.
    static std::unique_ptr<TimeEphemeris> open(const std::string& path);
    ~TimeEphemeris();

    /// TT - TDB periodic term in SECONDS at the given Teph Julian Date
    /// (two-part JD: whole days + fraction — TEMPO2 IFTE_DeltaT signature).
    /// TEMPO2's IF_deltaT multiplies this by 86400.
    double delta_t_seconds(double jd_whole, double jd_fraction) const;

    /// Time derivative of the TT-TDB term (seconds/day) — TEMPO2
    /// IFTE_DeltaTDot, used by the dilate-frequency einsteinRate path.
    double delta_t_dot_seconds_per_day(double jd_whole, double jd_fraction) const;

    /// Geocentric earth velocity and its derivative from the time ephemeris'
    /// second coefficient block (TEMPO2 IFTE_get_vE_vEDot). Velocity in
    /// units of light speed? — TEMPO2 uses earthVelDot scaled by 1/86400
    /// downstream; returned here exactly as IFTE_get_Vals provides them.
    struct EarthVelocity {
        double v[3];
        double v_dot[3];
    };
    EarthVelocity earth_velocity_dot(double jd_whole, double jd_fraction) const;

    /// (Implementation detail; public so the .cpp free functions can use it.)
    struct Impl;
    Impl* impl_ = nullptr;

private:
    TimeEphemeris() = default;
};

/// The FB90 time ephemeris (TIMEEPH FB90, Fairhead & Bretagnon via the
/// reference's FB_deltaT): reads `$PHAMETRON/ephemeris/TDB.1950.2050`
/// (big-endian records of Chebyshev coefficients) and returns the
/// Teph - TDB periodic term at MJD_TT.
class FbTimeEphemeris
{
public:
    /// Open and read the header of the TDB-TDT file. Throws
    /// phametron::Error(EphemerisError) on failure.
    static std::unique_ptr<FbTimeEphemeris> open(const std::string& path);
    ~FbTimeEphemeris();

    /// Teph - TDB term in seconds at mjd_tt (port of the reference's
    /// FB_deltaT; the caller subtracts IFTE_TEPH0 to get TT - TDB).
    double delta_t_seconds(long_double mjd_tt) const;

    struct Impl;
    Impl* impl_ = nullptr;

private:
    FbTimeEphemeris() = default;
};

} // namespace phametron
