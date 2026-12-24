// DDK binary orbit model — faithful port of TEMPO2 DDKmodel.C: DD with the
// Kopeikin corrections. The delay path below the apparent-parameter update
// is the DD core; the Kopeikin block (apparent inclination/orbit/parallax
// terms) runs before it and needs the per-TOA psrPos/earth_ssb, hence the
// TimingContext interface. double precision, expression order verbatim.
//
// Reference: Kopeikin 1995, ApJ 439, L5 (annual-orbital parallax);
// Kopeikin 1996, ApJ 467, L93 (apparent parameters with proper motion).

#include "phametron/model/binary/ddk.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDKModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    constexpr double pxconv = 1.74532925199432958E-2 / 3600.0e3; // mas -> rad
    constexpr double sunmass = 4.925490947e-6;
    constexpr double rad2deg = 180.0 / M_PI;
    constexpr double kaultsc = 499.00478364; // TEMPO2 AULTSC

    double dr = 0.0; // "WHAT SHOULD THESE BE SET TO?" — zero in DDKmodel.C
    double dth = 0.0;

    // KOM: longitude of the ascending node; KIN: inclination angle.
    const double kom_deg = static_cast<double>(model.numeric_or("KOM", 0.0L));
    const double kin_deg = static_cast<double>(model.numeric_or("KIN", 0.0L));
    const double sin_omega0 = std::sin(kom_deg * M_PI / 180.0);
    const double cos_omega0 = std::cos(kom_deg * M_PI / 180.0);
    const double ki = kin_deg * M_PI / 180.0;
    double si = std::sin(ki);
    const double ci = std::cos(ki);

    // Proper motion in rad/s.
    const double pmra = static_cast<double>(model.numeric_or("PMRA", 0.0L)) * M_PI
                        / (180.0 * 3600.0e3) / (365.25 * 86400.0);
    const double pmdec = static_cast<double>(model.numeric_or("PMDEC", 0.0L)) * M_PI
                         / (180.0 * 3600.0e3) / (365.25 * 86400.0);

    double dpara = 0.0;
    const ParameterValue* px = model.find_parameter("PX");
    if (px != nullptr && px->is_set) {
        dpara = static_cast<double>(px->value) * pxconv;
    }

    // Pulsar direction from the per-TOA psrPos (DDKmodel.C reads
    // obsn.psrPos, PM-propagated — cache.psr_position here).
    const double sin_delta = ctx.cache.psr_position[2];
    const double cos_delta = std::cos(std::asin(sin_delta));
    const double sin_alpha = ctx.cache.psr_position[1] / cos_delta;
    const double cos_alpha = ctx.cache.psr_position[0] / cos_delta;

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "DDK model requires PB > 0 (got {})", pb_ld);
    }
    const double pb = static_cast<double>(pb_ld * 86400.0L);
    const double an = 2.0 * M_PI / pb;
    const double k = static_cast<double>(model.numeric_or("OMDOT", 0.0L))
                     / (rad2deg * 365.25 * 86400.0 * an);

    const double m2 = static_cast<double>(model.numeric_or("M2", 0.0L)) * sunmass;
    const double t0 = static_cast<double>(model.numeric_or("T0", 0.0L));
    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0) * 86400.0;

    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));
    const double a0 = 0.0; // "WHAT SHOULD THIS BE SET TO?"
    const double b0 = 0.0;

    // NB: DDKmodel.C converts OM to radians HERE (omz = OM*pi/180) unlike
    // DDmodel.C (which keeps degrees and divides by rad2deg later).
    double omz = static_cast<double>(model.numeric_or("OM", 0.0L)) * M_PI / 180.0;

    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double xpbdot = static_cast<double>(model.numeric_or("XPBDOT", 0.0L));

    double asi = static_cast<double>(model.numeric_or("A1", 0.0L)) + xdot * tt0;
    const double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L)) + edot * tt0;
    const double er = ecc * (1.0 + dr);
    const double eth = ecc * (1.0 + dth);

    // Kopeikin 1996 Eq. 10: apparent inclination change rate.
    // NOTE: DDKmodel.C keeps TWO inclination variables — si = sin(KIN) at
    // the epoch (used by the parallax term, Eq. 19) and sini = sin(ki +
    // ki_dot*tt0) (used by Eq. 9's omz correction). Same for sin_omega/
    // cos_omega: they stay at the KOM (epoch-0) values.
    double sin_omega = sin_omega0;
    double cos_omega = cos_omega0;
    const double ki_dot = -pmra * sin_omega + pmdec * cos_omega;
    double ki_now = ki;
    ki_now += ki_dot * tt0;
    const double sini = std::sin(ki_now);
    const double cosi = std::cos(ki_now);
    const double tani = sini / cosi;

    // Kopeikin 1996 Eq. 8: apparent projected semi-major axis.
    asi += (asi * ki_dot / tani) * tt0;
    // Kopeikin 1996 Eq. 9: apparent longitude of periastron — divided by
    // the EVOLVED sini (DDKmodel.C computes sini = sin(ki + ki_dot*tt0)
    // before this line).
    omz += (pmra * cos_omega + pmdec * sin_omega) / sini * tt0;

    // Annual-orbital parallax (Kopeikin 1995 Eq. 15/16 with earth_ssb).
    const double delta_i0 = -ctx.cache.earth_ssb[0] / kaultsc * sin_alpha
                            + ctx.cache.earth_ssb[1] / kaultsc * cos_alpha;
    const double delta_j0 = -ctx.cache.earth_ssb[0] / kaultsc * sin_delta * cos_alpha
                            - ctx.cache.earth_ssb[1] / kaultsc * sin_delta * sin_alpha
                            + ctx.cache.earth_ssb[2] / kaultsc * cos_delta;

    const double xpr = delta_i0 * sin_omega - delta_j0 * cos_omega;
    const double ypr = delta_i0 * cos_omega + delta_j0 * sin_omega;

    // Kopeikin 1995 Eq. 18/19: apparent x/si/omega corrections. Eq. 19's
    // si is the EPOCH sin(KIN) (see above); Eq. 9's divisor is the evolved
    // sini (done above).
    asi += asi / tani * dpara * xpr;
    si += ci * dpara * xpr;
    omz -= 1.0 / sini * dpara * ypr;

    // Continue as for the DD model with the updated apparent parameters.
    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    double u = phase + ecc * std::sin(phase) * (1.0 + ecc * std::cos(phase));
    double du;
    do {
        du = (phase - (u - ecc * std::sin(u))) / (1.0 - ecc * std::cos(u));
        u = u + du;
    } while (std::fabs(du) > 1.0e-12);

    const double su = std::sin(u);
    const double cu = std::cos(u);
    const double onemecu = 1.0 - ecc * cu;
    const double cae = (cu - ecc) / onemecu;
    const double sae = std::sqrt(1.0 - std::pow(ecc, 2)) * su / onemecu;
    double ae = std::atan2(sae, cae);
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    ae = 2.0 * M_PI * orbits + ae - phase;
    const double omega = omz + k * ae;
    const double sw = std::sin(omega);
    const double cw = std::cos(omega);
    const double alpha = asi * sw;
    const double beta = asi * std::sqrt(1 - std::pow(eth, 2)) * cw;
    const double bg = beta + gamma;
    const double dre = alpha * (cu - er) + bg * su;
    const double drep = -alpha * su + bg * cu;
    const double drepp = -alpha * cu - bg * su;
    const double anhat = an / onemecu;

    const double sqr1me2 = std::sqrt(1 - std::pow(ecc, 2));
    const double cume = cu - ecc;
    const double brace = onemecu - si * (sw * cume + sqr1me2 * cw * su);
    const double dlogbr = std::log(brace);
    const double ds = -2 * m2 * dlogbr;
    const double da =
        a0 * (std::sin(omega + ae) + ecc * sw) + b0 * (std::cos(omega + ae) + ecc * cw);

    const double d2bar = dre
                             * (1 - anhat * drep
                                + (std::pow(anhat, 2))
                                      * (std::pow(drep, 2) + 0.5 * dre * drepp
                                         - 0.5 * ecc * su * dre * drep / onemecu))
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

} // namespace phametron
