// DDGR binary orbit model — faithful port of TEMPO2 DDGRmodel.C including
// its mass2dd helper (GR relations between masses and DD parameters).
// double precision and expression order verbatim.
//
// Differences from the DD core that DDGRmodel.C introduces (all replicated):
//   - er/eth from GR-derived dr/dth (masses via mass2dd);
//   - Kepler iteration with the fac form and a 1e-14 tolerance (1e-12 in
//     DDmodel.C);
//   - ae from the tan half-angle identity (not atan2);
//   - omega with the xomdot extra term (hardcoded zero);
//   - a0 = afac*a0aligned with a0aligned = an*ar/(2*pi*f0*si*sqrt(1-e^2));
//   - brace <= 0 is a hard error.
//
// Reference: Taylor & Weisberg 1989, ApJ 345, 434; Damour & Deruelle 1986.

#include "phametron/model/binary/ddgr.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

// TEMPO2 DDGRmodel.C mass2dd: GR relations between (mtot, m2) and the DD
// parameters (arr = relative semi-major axis, ar, xk = periastron advance
// per orbit, si, gamma, pbdot). double precision verbatim.
struct DDGRMasses {
    double arr;
    double ar;
    double xk;
    double si;
    double gamma;
    double pbdot;
};

DDGRMasses mass2dd(double am, double am2, double x, double ecc, double an)
{
    constexpr double sunmass = 4.925490947e-6;
    constexpr double arrtol = 1.0e-10;

    DDGRMasses out;
    const double m = am * sunmass;
    const double m2 = am2 * sunmass;
    const double m1 = m - m2;
    if (m < 0) {
        PHAMETRON_THROW(ParFileError, "problem in DDGR model (MTOT < 0)");
    }
    const double arr0 = std::pow(m / (an * an), 1.0 / 3.0);
    out.arr = arr0;
    double arrold;
    do {
        arrold = out.arr;
        out.arr = arr0
                  * std::pow(1.0 + (m1 * m2 / std::pow(m, 2) - 9.0) * 0.5 * m / (out.arr),
                             2.0 / 3.0);
    } while (std::fabs((out.arr - arrold) / out.arr) > arrtol);

    out.arr = arr0
              * std::pow(1.0 + (m1 * m2 / std::pow(m, 2) - 9.0) * 0.5 * m / (out.arr),
                         2.0 / 3.0);
    out.ar = out.arr * m2 / m;

    out.si = x / out.ar;
    // The Keplerian value of arr for consistency (DDGRmodel.C comment).
    out.xk = 3.0 * m / (arr0 * (1.0 - ecc * ecc));
    out.gamma = ecc * m2 * (m1 + 2 * m2) / (an * arr0 * m);
    out.pbdot = -(96.0 * 2.0 * M_PI / 5.0) * std::pow(an, 5.0 / 3.0)
                * std::pow(1.0 - std::pow(ecc, 2), -3.5)
                * (1 + (73.0 / 24) * std::pow(ecc, 2) + (37.0 / 96) * std::pow(ecc, 4))
                * m1 * m2 * std::pow(m, -1.0 / 3.0);
    return out;
}

} // namespace

long_double DDGRModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;
    const double rad2deg = 180.0 / M_PI;
    constexpr double sunmass = 4.925490947e-6;

    const double t0 = static_cast<double>(model.numeric_or("T0", 0.0L));
    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0) * 86400.0;

    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double xomdot = 0.0; // "WHAT SHOULD THIS BE???" — zero in DDGRmodel.C
    const double afac = 0.0;   // ditto

    const double si_in = static_cast<double>(model.numeric_or("SINI", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "DDGR model requires PB > 0 (got {})", pb_ld);
    }
    const double pb = static_cast<double>(pb_ld * 86400.0L);
    const double an = 2.0 * M_PI / pb;

    const double am = static_cast<double>(model.numeric_or("MTOT", 0.0L));

    const double omz = static_cast<double>(model.numeric_or("OM", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double pbdot_in = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double xpbdot = static_cast<double>(model.numeric_or("XPBDOT", 0.0L));

    const double x = static_cast<double>(model.numeric_or("A1", 0.0L)) + xdot * tt0;
    const double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L)) + edot * tt0;

    // GR-derived DD parameters; mass2dd overwrites si/gamma/pbdot.
    const DDGRMasses gr = mass2dd(am, am2, x, ecc, an);
    const double si = gr.si;
    const double gamma = gr.gamma;
    const double pbdot = gr.pbdot;
    (void)si_in;
    (void)pbdot_in;

    const double k = gr.xk;
    const double m = am * sunmass;
    const double m2 = am2 * sunmass;
    const double m1 = m - m2;

    const double dr =
        (3.0 * std::pow(m1, 2) + 6.0 * m1 * m2 + 2.0 * std::pow(m2, 2)) / (gr.arr * m);
    const double er = ecc * (1.0 + dr);
    const double dth = (3.5 * m1 * m1 + 6 * m1 * m2 + 2 * m2 * m2) / (gr.arr * m);
    const double eth = ecc * (1.0 + dth);

    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    // Kepler iteration with the fac form and 1e-14 tolerance (DDGRmodel.C).
    double u = phase + ecc * std::sin(phase) * (1.0 + ecc * std::cos(phase));
    double du;
    do {
        const double fac = 1.0 / (1.0 - ecc * std::cos(u));
        du = (phase - (u - ecc * std::sin(u))) * fac;
        u = u + du;
    } while (std::fabs(du) > 1.0e-14);

    // DD equations 17a, 29 (tan half-angle identity instead of atan2).
    double ae = 2.0 * std::atan(std::sqrt((1 + ecc) / (1 - ecc)) * std::tan(0.5 * u));
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    ae = 2.0 * M_PI * orbits + ae - phase;
    const double omega =
        omz / rad2deg + (k + xomdot / (an * rad2deg * 365.25 * 86400.0)) * ae;

    // DD equations 46-52.
    const double su = std::sin(u);
    const double cu = std::cos(u);
    const double sw = std::sin(omega);
    const double cw = std::cos(omega);
    const double alpha = x * sw;
    const double beta = x * std::sqrt(1 - std::pow(eth, 2)) * cw;
    const double bg = beta + gamma;
    const double dre = alpha * (cu - er) + bg * su;
    const double drep = -alpha * su + bg * cu;
    const double drepp = -alpha * cu - bg * su;
    const double onemecu = 1.0 - ecc * cu;
    const double anhat = an / onemecu;

    // DD equations 26, 27, 57.
    const double cume = cu - ecc;
    const double sqr1me2 = std::sqrt(1 - std::pow(ecc, 2));
    const double brace = onemecu - si * (sw * cume + sqr1me2 * cw * su);
    if (brace <= 0) {
        PHAMETRON_THROW(NumericalError, "in DDGR model, brace < 0");
    }
    const double dlogbr = std::log(brace);
    const double ds = -2 * m2 * dlogbr;

    // Aberration term: a0aligned from GR, scaled by afac (zero by default).
    const double a0aligned = an * gr.ar / (2.0 * M_PI * f0 * si * sqr1me2);
    const double a0 = afac * a0aligned;
    const double b0 = 0.0;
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
