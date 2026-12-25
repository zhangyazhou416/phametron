// TT->TDB implementation — faithful port of TEMPO2 tt2tdb.C, SI_UNITS +
// TIMEEPH IF99 path. Constants from ifteph.h, verbatim.

#include "phametron/clock/time_ephemeris.hpp"
#include "phametron/clock/tt_tdb.hpp"

#include <cmath>

namespace phametron {

namespace {
// ifteph.h constants (verbatim).
constexpr long_double kIfteJd0 = 2443144.5003725L; // Epoch of TCB/TCG/TT
constexpr long_double kIfteMjd0 = 43144.0003725L;
constexpr long_double kIfteTeph0 = -65.564518e-6L;
constexpr long_double kIfteLc = 1.48082686742e-8L;
constexpr long_double kIfteKm1 = 1.55051979176e-8L;
constexpr long_double kIfteK = 1.0L + kIfteKm1;
} // namespace

TtTdbResult compute_tt_tdb(const TtTdbInput& input, const TimeEphemeris& time_ephemeris)
{
    // TEMPO2 IF_deltaT: evaluate at a two-part JD built by truncating mjd_tt.
    const long_double mjd_tt = input.mjd_tt.days;
    double delta_t = 0.0;
    if (input.fb_ephemeris != nullptr) {
        // tt2tdb.C:96: TIMEEPH FB90 uses FB_deltaT minus IFTE_TEPH0 (the FB
        // code returns Teph-TDB rather than TT-TDB).
        delta_t = static_cast<double>(
            static_cast<long_double>(input.fb_ephemeris->delta_t_seconds(mjd_tt))
            - kIfteTeph0);
    } else {
        delta_t = time_ephemeris.delta_t_seconds(
                      2400000.0 + static_cast<int>(mjd_tt),
                      0.5 + static_cast<double>(mjd_tt - static_cast<int>(mjd_tt)))
                  * 86400.0;
    }

    // Observatory term — TEMPO2:
    //   obsTerm = dot(earthVel, observatory_earth) / (1-IFTE_LC)
    //   SI_UNITS: obsTerm /= IFTE_K^2  (both vectors already in SI)
    // For '@'/'coe' observatory_earth is zero, so this vanishes; the earth
    // velocity is still consumed exactly as the original does.
    double obs_term = 0.0;
    double obs_term_dot = 0.0;
    {
        const double* earth_vel = input.earth_velocity_lts_per_day;
        const double* obs_pos = input.observatory_position_lts;
        const double dot = earth_vel[0] * obs_pos[0] + earth_vel[1] * obs_pos[1]
                           + earth_vel[2] * obs_pos[2];
        obs_term = dot / (1.0 - static_cast<double>(kIfteLc));
        // tt2tdb.C: SI_UNITS divides obsTerm by IFTE_K^2, TDB_UNITS by IFTE_K.
        obs_term /= input.tdb_units ? static_cast<double>(kIfteK)
                                    : static_cast<double>(kIfteK * kIfteK);

        // dilate-frequency path (tt2tdb.C): obsTermDot uses the earth
        // velocity DOT (from the time ephemeris, scaled 1/86400) and siteVel.
        // NOTE: TEMPO2's SI branch divides obsTerm (not obsTermDot) by K^2 —
        // replicated verbatim; both terms vanish for '@'/'coe' anyway.
        if (input.dilate_freq) {
            double earth_vel_dot[3];
            for (int k = 0; k < 3; ++k) {
                earth_vel_dot[k] = input.earth_velocity_dot[k] / 86400.0;
            }
            double obs_dot = earth_vel_dot[0] * obs_pos[0] + earth_vel_dot[1] * obs_pos[1]
                             + earth_vel_dot[2] * obs_pos[2];
            const double* site_vel = input.observatory_velocity_lts;
            obs_dot += earth_vel[0] * site_vel[0] + earth_vel[1] * site_vel[1]
                       + earth_vel[2] * site_vel[2];
            obs_term_dot = obs_dot / (1.0 - static_cast<double>(kIfteLc));
            obs_term /= static_cast<double>(kIfteK * kIfteK);
        }
    }

    // Teph : Irwin & Fukushima (1999) Eq. 13.
    TtTdbResult out;
    out.teph_correction_seconds = kIfteTeph0 + static_cast<long_double>(obs_term)
                                  + static_cast<long_double>(delta_t) / (1.0L - kIfteLc);

    // tt2tdb.C: TDB_UNITS sets correctionTT_TB = Teph (the ternary in the
    // original is `- (1? 0.0 : IFTE_TEPH0)` -> - 0.0); SI_UNITS adds the
    // TCB drift term and K-scales the Teph part.
    if (input.tdb_units) {
        out.tb_correction_seconds = out.teph_correction_seconds;
    } else {
        out.tb_correction_seconds = kIfteKm1 * (mjd_tt - kIfteMjd0) * 86400.0L
                                    + kIfteK * (out.teph_correction_seconds - kIfteTeph0);
    }

    if (input.dilate_freq) {
        // double arithmetic preserved from the original expression.
        const double rate =
            1.0 + obs_term_dot
            + input.delta_t_dot_seconds_per_day / (1.0 - static_cast<double>(kIfteLc));
        out.einstein_rate = input.tdb_units ? rate : static_cast<double>(kIfteK) * rate;
    }

    return out;
}

} // namespace phametron
