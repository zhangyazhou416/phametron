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
// The delay and the derivative branch (DDGRmodel.C:268-297) share the
// per-TOA prelude through compute_ddgr_state; the MTOT/M2 partials run the
// full GR mass-derivative chain (DDGRmodel.C:230-265).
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

// Per-TOA prelude shared by the delay and the derivative.
struct DDGRState {
    double tt0 = 0.0;     // time since T0, seconds
    double pb = 0.0;      // orbital period, seconds
    double an = 0.0;      // mean motion 2π/PB, rad/s
    double si = 0.0;      // sin i derived by mass2dd (x / ar)
    double gamma = 0.0;   // GR Einstein delay (mass2dd)
    double pbdot = 0.0;   // GR orbital decay (mass2dd)
    double k = 0.0;       // GR periastron advance per orbit (xk = 3m/(arr0(1−e²)))
    double m = 0.0;       // total mass, seconds (MTOT·SUNMASS)
    double m2 = 0.0;      // companion mass, seconds (M2·SUNMASS)
    double arr = 0.0;     // GR relative semi-major axis (mass2dd arr)
    double dr = 0.0;      // DD Δr eccentricity correction (GR)
    double dth = 0.0;     // DD Δθ eccentricity correction (GR)
    double er = 0.0;      // ecc·(1 + dr)
    double eth = 0.0;     // ecc·(1 + dth)
    double ecc = 0.0;     // ECC + EDOT·tt0
    double x = 0.0;       // A1 + A1DOT·tt0
    double phase = 0.0;   // mean anomaly at the TOA, rad
    double u = 0.0;       // eccentric anomaly (Kepler solution), rad
    double ae = 0.0;      // 2π·orbits + true-anomaly-term − phase
    double omega = 0.0;   // ω (rad) — omz + k·ae (+ xomdot term = 0)
    double su = 0.0;      // sin u
    double cu = 0.0;      // cos u
    double sw = 0.0;      // sin ω
    double cw = 0.0;      // cos ω
    double onemecu = 0.0; // 1 − e·cos u
    double sqr1me2 = 0.0; // sqrt(1 − e²)
    double cume = 0.0;    // cos u − e
    double brace = 0.0;   // Shapiro horizon factor (brace <= 0 throws)
    double dlogbr = 0.0;  // log(brace)
    double f0 = 0.0;      // spin frequency (used by the a0aligned term)
    double ar = 0.0;      // GR companion semi-major axis = arr·m2/m
};

DDGRState compute_ddgr_state(const TimingModel& model, const MJD& bbat)
{
    DDGRState st;
    const double rad2deg = 180.0 / M_PI;
    constexpr double sunmass = 4.925490947e-6;

    const double t0 = static_cast<double>(model.numeric_or("T0", 0.0L));
    const double ct = static_cast<double>(bbat.days);
    st.tt0 = (ct - t0) * 86400.0;

    st.f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double xomdot = 0.0; // "WHAT SHOULD THIS BE???" — zero in DDGRmodel.C
    const double afac = 0.0;   // ditto

    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "DDGR model requires PB > 0 (got {})", pb_ld);
    }
    st.pb = static_cast<double>(pb_ld * 86400.0L);
    st.an = 2.0 * M_PI / st.pb;

    const double am = static_cast<double>(model.numeric_or("MTOT", 0.0L));

    const double omz = static_cast<double>(model.numeric_or("OM", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double xpbdot = static_cast<double>(model.numeric_or("XPBDOT", 0.0L));

    st.x = static_cast<double>(model.numeric_or("A1", 0.0L)) + xdot * st.tt0;
    st.ecc = static_cast<double>(model.numeric_or("ECC", 0.0L)) + edot * st.tt0;

    // GR-derived DD parameters; mass2dd overwrites si/gamma/pbdot.
    const DDGRMasses gr = mass2dd(am, am2, st.x, st.ecc, st.an);
    st.si = gr.si;
    st.gamma = gr.gamma;
    st.pbdot = gr.pbdot;

    st.k = gr.xk;
    st.m = am * sunmass;
    st.m2 = am2 * sunmass;
    st.arr = gr.arr;
    const double m1 = st.m - st.m2;

    st.dr = (3.0 * std::pow(m1, 2) + 6.0 * m1 * st.m2 + 2.0 * std::pow(st.m2, 2))
            / (gr.arr * st.m);
    st.er = st.ecc * (1.0 + st.dr);
    st.dth = (3.5 * m1 * m1 + 6 * m1 * st.m2 + 2 * st.m2 * st.m2) / (gr.arr * st.m);
    st.eth = st.ecc * (1.0 + st.dth);

    const double orbits =
        st.tt0 / st.pb - 0.5 * (st.pbdot + xpbdot) * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    // Kepler iteration with the fac form and 1e-14 tolerance (DDGRmodel.C).
    double u =
        st.phase + st.ecc * std::sin(st.phase) * (1.0 + st.ecc * std::cos(st.phase));
    double du;
    do {
        const double fac = 1.0 / (1.0 - st.ecc * std::cos(u));
        du = (st.phase - (u - st.ecc * std::sin(u))) * fac;
        u = u + du;
    } while (std::fabs(du) > 1.0e-14);
    st.u = u;

    // DD equations 17a, 29 (tan half-angle identity instead of atan2).
    double ae =
        2.0 * std::atan(std::sqrt((1 + st.ecc) / (1 - st.ecc)) * std::tan(0.5 * u));
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    st.ae = 2.0 * M_PI * orbits + ae - st.phase;
    st.omega =
        omz / rad2deg + (st.k + xomdot / (st.an * rad2deg * 365.25 * 86400.0)) * st.ae;

    // DD equations 46-52.
    st.su = std::sin(u);
    st.cu = std::cos(u);
    st.sw = std::sin(st.omega);
    st.cw = std::cos(st.omega);
    const double alpha = st.x * st.sw;
    const double beta = st.x * std::sqrt(1 - std::pow(st.eth, 2)) * st.cw;
    const double bg = beta + st.gamma;
    const double dre = alpha * (st.cu - st.er) + bg * st.su;
    const double drep = -alpha * st.su + bg * st.cu;
    const double drepp = -alpha * st.cu - bg * st.su;
    st.onemecu = 1.0 - st.ecc * st.cu;
    const double anhat = st.an / st.onemecu;

    // DD equations 26, 27, 57.
    st.cume = st.cu - st.ecc;
    st.sqr1me2 = std::sqrt(1 - std::pow(st.ecc, 2));
    st.brace = st.onemecu - st.si * (st.sw * st.cume + st.sqr1me2 * st.cw * st.su);
    if (st.brace <= 0) {
        PHAMETRON_THROW(NumericalError, "in DDGR model, brace < 0");
    }
    st.dlogbr = std::log(st.brace);
    const double ds = -2 * st.m2 * st.dlogbr;

    // Aberration term: a0aligned from GR, scaled by afac (zero by default).
    const double a0aligned = st.an * gr.ar / (2.0 * M_PI * st.f0 * st.si * st.sqr1me2);
    const double a0 = afac * a0aligned;
    const double b0 = 0.0;
    const double da = a0 * (std::sin(st.omega + st.ae) + st.ecc * st.sw)
                      + b0 * (std::cos(st.omega + st.ae) + st.ecc * st.cw);

    const double d2bar =
        dre
            * (1 - anhat * drep
               + (std::pow(anhat, 2))
                     * (std::pow(drep, 2) + 0.5 * dre * drepp
                        - 0.5 * st.ecc * st.su * dre * drep / st.onemecu))
        + ds + da;
    st.ar = gr.ar;
    (void)d2bar;
    return st;
}

} // namespace

long_double DDGRModel::delay_seconds(const TimingContext& ctx) const
{
    const DDGRState st =
        compute_ddgr_state(ctx.model, ctx.cache.barycentric_arrival_time);
    const double alpha = st.x * st.sw;
    const double beta = st.x * std::sqrt(1 - std::pow(st.eth, 2)) * st.cw;
    const double bg = beta + st.gamma;
    const double dre = alpha * (st.cu - st.er) + bg * st.su;
    const double drep = -alpha * st.su + bg * st.cu;
    const double drepp = -alpha * st.cu - bg * st.su;
    const double anhat = st.an / st.onemecu;
    const double ds = -2 * st.m2 * st.dlogbr;
    const double a0aligned = st.an * st.ar / (2.0 * M_PI * st.f0 * st.si * st.sqr1me2);
    const double a0 = 0.0 * a0aligned; // afac = 0 (DDGRmodel.C)
    const double b0 = 0.0;
    const double da = a0 * (std::sin(st.omega + st.ae) + st.ecc * st.sw)
                      + b0 * (std::cos(st.omega + st.ae) + st.ecc * st.cw);
    const double d2bar =
        dre
            * (1 - anhat * drep
               + (std::pow(anhat, 2))
                     * (std::pow(drep, 2) + 0.5 * dre * drepp
                        - 0.5 * st.ecc * st.su * dre * drep / st.onemecu))
        + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

long_double DDGRModel::delay_derivative_seconds(const TimingContext& ctx,
                                                const std::string& canonical_name) const
{
    // DDGRmodel.C:270-297 — the DD Eq. 62a-62k partials plus the full GR
    // mass-derivative chain for the M2/MTOT partials. DDGR derives si,
    // gamma, pbdot and the periastron advance from (MTOT, M2) via mass2dd,
    // so the M2/MTOT columns must differentiate through the GR relations —
    // hence the long chain of arr/ar derivatives below.
    const DDGRState s = compute_ddgr_state(ctx.model, ctx.cache.barycentric_arrival_time);
    constexpr double kSunMass = 4.925490947e-6;

    // DD Eq. 62a-62k partial-derivative building blocks:
    //   csigma (∂dre/∂phase), ce (∂/∂e), cx (∂/∂x), comega (∂/∂ω),
    //   cgamma = sin u (∂/∂GAMMA), csi (∂/∂sin i).
    const double csigma = s.x * (-s.sw * s.su + s.sqr1me2 * s.cw * s.cu) / s.onemecu;
    const double ce = s.su * csigma - s.x * s.sw - s.ecc * s.x * s.cw * s.su / s.sqr1me2;
    const double cx = s.sw * s.cume + s.sqr1me2 * s.cw * s.su;
    const double comega = s.x * (s.cw * s.cume - s.sqr1me2 * s.sw * s.su);
    const double cgamma = s.su;
    const double csi = 2 * s.m2 * (s.sw * s.cume + s.sqr1me2 * s.cw * s.su) / s.brace;

    // GR mass-derivative chain (DDGRmodel.C:230-265), verbatim.
    // The chain mixes the orbit-shape derivatives (darr/dm, darr/dm2) with
    // the GR parameter derivatives (gamma, k, dr, dth, si, pbdot, each a
    // function of the two masses) to build ∂delay/∂M2 and ∂delay/∂MTOT:
    //   an0 = sqrt(m/arr³) — Keplerian mean motion from the GR mass m.
    const double an0 = std::sqrt(s.m / std::pow(s.arr, 3));
    // m1 = pulsar mass; fact1..fact5 are the DDGRmodel.C premixed terms of
    // the arr(m, m2) implicit-derivative solution (mass2dd iteration).
    const double m1 = s.m - s.m2;
    const double fact1 =
        (s.m / (2 * s.arr)) * ((s.m - s.m2) * s.m2 / std::pow(s.m, 2) - 9);
    const double fact2 = (3 * s.m / (2 * std::pow(s.arr, 4))) * (1.0 + fact1);
    const double fact3 =
        (s.m / 2 * s.arr) * (s.m2 / std::pow(s.m, 2) - 2 * m1 * s.m2 / std::pow(s.m, 3));
    const double fact4 = (1 + fact1) * 3 * s.m / (2 * std::pow(s.arr, 4) * an0);
    const double fact5 = an0 * fact1 / s.arr;

    const double denumm =
        (1 + fact1) / (2 * std::pow(s.arr, 3) * an0) + an0 * (fact1 / s.m + fact3);
    const double denomm = fact4 + fact5;
    const double darrdm = denumm / denomm;

    // darr/dm and darr/dm2: derivatives of the GR relative semi-major axis
    // arr with respect to the total mass m and the companion mass m2.
    const double dnum = an0 * (s.m - 2 * s.m2) / (2 * s.arr * s.m);
    const double denom = an0 * fact1 / s.arr + fact2 / an0;
    const double darrdm2 = dnum / denom;

    const double dr = (3.0 * std::pow(m1, 2) + 6.0 * m1 * s.m2 + 2.0 * std::pow(s.m2, 2))
                      / (s.arr * s.m);
    const double dth = (3.5 * m1 * m1 + 6 * m1 * s.m2 + 2 * s.m2 * s.m2) / (s.arr * s.m);

    const double dgmdm2 =
        ((s.m + 2 * s.m2) / s.arr - (s.m2 * (s.m + s.m2) * darrdm2 / std::pow(s.arr, 2)))
        * s.ecc / (s.an * s.m);
    const double cdth = -s.ecc * s.ecc * s.x * s.cw * s.su / s.sqr1me2;
    const double dthdm2 = -dth * darrdm2 / s.arr - (s.m + s.m2) / (s.arr * s.m);

    const double k = s.k;
    const double dkdm = k / s.m - k * darrdm / s.arr;
    const double dsidm2 = -(s.m * s.x / (s.arr * s.m2)) * (1.0 / s.m2 + darrdm2 / s.arr);
    const double ck = s.ae * comega;
    const double dkdm2 = -k * darrdm2 / s.arr;
    const double cdr = -s.ecc * s.x * s.sw;
    const double ddrdm2 = -dr * darrdm2 / s.arr - 2 * s.m2 / (s.arr * s.m);
    const double dtdm2 = -2 * s.dlogbr;

    const double csini = 2 * s.m2 * (s.sw * s.cume + s.sqr1me2 * s.cw * s.su) / s.brace;

    const double dsidm = -(s.m * s.x / (s.arr * s.m2)) * (-1.0 / s.m + darrdm / s.arr);
    const double dpbdm = s.pbdot / (s.m - s.m2) - s.pbdot / (3 * s.m);
    const double cpbdot = -csigma * s.an * std::pow(s.tt0, 2) / (2 * s.pb);
    const double ddrdm = -dr / s.m - dr * darrdm / s.arr + 6 / s.arr;

    const double dpbdm2 = s.pbdot / s.m2 - s.pbdot / (s.m - s.m2);

    const double cm2_full = dtdm2 + cgamma * dgmdm2 + csini * dsidm2 + ck * dkdm2
                            + cdr * ddrdm2 + cdth * dthdm2 + cpbdot * dpbdm2;

    const double fact6 = 1.0 / (s.arr * s.m);
    const double fact7 = -(s.m + s.m2) / (s.arr * std::pow(s.m, 2));
    const double fact8 = -(s.m + s.m2) * darrdm / (std::pow(s.arr, 2) * s.m);
    const double dgamdm = (s.ecc * s.m2 / s.an) * (fact6 + fact7 + fact8);

    const double dthdm =
        -dth / s.m - dth * darrdm / s.arr + (7 * s.m - s.m2) / (s.arr * s.m);

    const double cm = ck * dkdm + cgamma * dgamdm + cdr * ddrdm + cdth * dthdm
                      + cpbdot * dpbdm + csini * dsidm;

    // ∂/∂PB: mean motion 2π/PB → csigma·an·tt0/PB.
    if (canonical_name == "PB")
        return -csigma * s.an * 86400.0 * s.tt0 / (s.pb * 86400.0);
    // ∂/∂A1, ∂/∂ECC, ∂/∂OM: the core DD partials.
    if (canonical_name == "A1")
        return cx;
    if (canonical_name == "ECC")
        return ce;
    if (canonical_name == "OM")
        return comega;
    // ∂/∂T0: T0 shifts tt0 by −86400 s → csigma·an·SECDAY.
    if (canonical_name == "T0")
        return -csigma * s.an * 86400.0;
    // ∂/∂PBDOT and ∂/∂XPBDOT: same quadratic orbit-count partial (DDGR
    // uses the GR pbdot, so both names map to the identical expression).
    if (canonical_name == "PBDOT")
        return 0.5 * s.tt0 * (-csigma * s.an * 86400.0 * s.tt0 / (s.pb * 86400.0));
    if (canonical_name == "XPBDOT")
        return 0.5 * s.tt0 * (-csigma * s.an * 86400.0 * s.tt0 / (s.pb * 86400.0));
    // ∂/∂SINI: Shapiro partial (note: in DDGR si is derived from the
    // masses, so the SINI column exists only for the reference's formula).
    if (canonical_name == "SINI")
        return csi;
    // ∂/∂M2 and ∂/∂MTOT: the full GR mass-derivative chain results
    // (cm2_full, cm), scaled by SUNMASS (masses are in solar masses).
    if (canonical_name == "M2")
        return cm2_full * kSunMass;
    if (canonical_name == "MTOT")
        return cm * kSunMass;
    // ∂/∂A1DOT: x = A1 + A1DOT·tt0 → cx·tt0.
    if (canonical_name == "A1DOT")
        return cx * s.tt0;
    (void)cdth;
    (void)dthdm;
    return 0.0L;
}

} // namespace phametron
