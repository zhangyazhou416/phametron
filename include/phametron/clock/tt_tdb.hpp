#pragma once

// TT -> TDB/Teph correction — port of TEMPO2 tt2tdb.C (SI_UNITS + IF99 path,
// the TEMPO2 defaults).
//
//   deltaT            = IF99 time ephemeris at mjd_tt                [seconds]
//   obsTerm           = dot(earth_velocity, observatory_position)/(1-LC)
//                       (zero for geocentric '@'/'coe' observations)
//   correctionTT_Teph = IFTE_TEPH0 + obsTerm + deltaT/(1-IFTE_LC)
//   correctionTT_TB   = IFTE_KM1*(mjd_tt-IFTE_MJD0)*86400          [TDB units]
//                     + IFTE_K*(correctionTT_Teph - IFTE_TEPH0)    [SI units]
//
// TDB_UNITS (TEMPO1 emulation, UNITS TDB): correctionTT_TB = Teph (the
// TCB drift term is dropped), obsTerm /= IFTE_K instead of IFTE_K^2, and
// einsteinRate is not K-scaled — tt2tdb.C's if(units == TDB_UNITS) branches.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

namespace phametron {

class TimeEphemeris;   // fwd (clock/time_ephemeris.hpp)
class FbTimeEphemeris; // fwd (clock/time_ephemeris.hpp)

/// Inputs for the TT→TDB computation of one observation.
struct TtTdbInput {
    MJD mjd_tt;                                    ///< SAT + clock corrections (days)
    const double* earth_velocity_lts_per_day;      ///< earth_ssb[3..5], light s/day
    const double* observatory_position_lts;        ///< observatory_earth (0 for coe)
    const double* observatory_velocity_lts;        ///< siteVel (zeros for '@'/'coe')
    const double* earth_velocity_dot;              ///< d(earth velocity)/dt from the
                                                   ///< time ephemeris' second block
    bool dilate_freq;                              ///< TEMPO2 DILATEFREQ (default on)
    double delta_t_dot_seconds_per_day;            ///< IFTE_DeltaTDot at mjd_tt
    bool tdb_units = false;                        ///< TEMPO2 UNITS TDB (TEMPO1
                                                   ///  emulation) instead of SI/TCB
    const FbTimeEphemeris* fb_ephemeris = nullptr; ///< FB90 deltaT source
                                                   ///  (TIMEEPH FB90); null =
                                                   ///  IF99
};

/// Outputs — TEMPO2 obsn.correctionTT_Teph / correctionTT_TB / einsteinRate.
struct TtTdbResult {
    long_double teph_correction_seconds = 0; ///< TT -> Teph
    long_double tb_correction_seconds = 0;   ///< TT -> TDB (SI_UNITS formula)
    double einstein_rate = 0;                ///< dTB/dTT (dilate-frequency path;
                                             ///< 0 when dilate_freq is false)
};

/// Compute the corrections for one observation.
/// @param time_ephemeris the opened IF99 file ($TEMPO2/ephemeris/TIMEEPH_short.te405)
TtTdbResult compute_tt_tdb(const TtTdbInput& input, const TimeEphemeris& time_ephemeris);

} // namespace phametron
