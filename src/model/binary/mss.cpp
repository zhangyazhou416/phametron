// MSS binary orbit model — faithful port of TEMPO2 MSSmodel.C: the DD orbit
// with the Wex-style secular evolution of x/omega (via ae, the eccentric
// term, rather than tt0), plus the SHAPMAX Shapiro parametrisation and the
// orbital-parallax term (ORBPX). double precision, expression order
// verbatim.
//
// Notable conventions replicated:
//   - e2dot/ORBPX carry built-in 1e-20/1/3.086e21 scalings at read time;
//   - xi/xii/oii scaled from A1DOT/A2DOT/OM2DOT by 1e-20/an^2;
//   - x and omega evolve with ae (not tt0): x = x0 + xi*ae + xii*ae^2/2;
//   - Kepler iteration tolerance 1e-14 (1e-12 in plain DD);
//   - shapparam = -log(brace') added as -SHAPMAX*shapparam on top of d2bar;
//   - the orbital parallax term cpx subtracted when ORBPX set.
//
// Reference: Wex 1998 (formalism); MSS as implemented in TEMPO2
// (MSSmodel.C — "MSS" = modified DD with secular terms).

#include "phametron/model/binary/mss.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

// Per-TOA prelude shared by the delay and the derivative (MSSmodel.C).
// Every member is a quantity of the MSS orbit evaluation at the current
// observation; the derivative branch (MSSmodel.C:242-266) reads the same
// intermediates as the DD Eq. 62a-62k partials. double, like the original.
struct MssState {
    double pb = 0.0;        // orbital period, seconds
    double pbdot = 0.0;     // orbital period derivative
    double an = 0.0;        // mean motion 2π/PB, rad/s
    double si = 0.0;        // sin(i)
    double m2 = 0.0;        // companion mass in TEMPO2 TSUN units (am2*SUNMASS)
    double gamma = 0.0;     // Einstein delay, s
    double edot = 0.0;      // EDOT (eccentricity derivative)
    double tt0 = 0.0;       // time since T0, seconds
    double ecc = 0.0;       // ECC + EDOT·tt0 + ½·E2DOT·tt0²
    double er = 0.0;        // eccentricity with the DR correction (e(1+DR))
    double eth = 0.0;       // eccentricity with the DTH correction (e(1+DTH))
    double phase = 0.0;     // mean anomaly at the TOA, rad [0, 2π)
    double u = 0.0;         // eccentric anomaly (Kepler solution), rad
    double su = 0.0;        // sin(u)
    double cu = 0.0;        // cos(u)
    double onemecu = 0.0;   // 1 − e·cos(u)
    double ae = 0.0;        // 2π·orbits + true-anomaly-term − phase ("ae")
    double x = 0.0;         // A1 + ξ·ae + ½·ξ₂·ae² (Wex secular x(ae))
    double omega = 0.0;     // ω0 + κκ·ae + ½·ω₂·ae² (Wex secular ω(ae)), rad
    double sw = 0.0;        // sin(omega)
    double cw = 0.0;        // cos(omega)
    double sqr1me2 = 0.0;   // sqrt(1 − e²)
    double cume = 0.0;      // cu − e
    double brace = 0.0;     // Shapiro horizon factor
    double dlogbr = 0.0;    // log(brace)
    double shapparam = 0.0; // −log(brace') — the SHAPMAX parametrisation term
    double cpx = 0.0;       // the ORBPX orbital-parallax term
};

MssState compute_mss_state(const TimingModel& model, const MJD& bbat)
{
    MssState st;
    constexpr double rad = 180.0 / M_PI;
    constexpr double sunmass = 4.925490947e-6;

    // Parameter unpacking — the reference's built-in scalings at read time:
    //   E2DOT carries 1e-20 (÷an² later), ORBPX carries 1/3.086e21;
    //   A1DOT/A2DOT/OM2DOT enter the secular x(ae)/ω(ae) expansions.
    st.pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double x2dot = static_cast<double>(model.numeric_or("A2DOT", 0.0L));
    const double e2dot = static_cast<double>(model.numeric_or("E2DOT", 0.0L)) * 1e-20;
    const double orbpx = static_cast<double>(model.numeric_or("ORBPX", 0.0L)) / 3.086e21;
    const double dth = static_cast<double>(model.numeric_or("DTH", 0.0L));
    st.si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    const double a0 = static_cast<double>(model.numeric_or("A0", 0.0L));
    const double b0 = static_cast<double>(model.numeric_or("B0", 0.0L));
    const double dr = static_cast<double>(model.numeric_or("DR", 0.0L));
    const double omdot_in = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    st.gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));
    const double om2dot = static_cast<double>(model.numeric_or("OM2DOT", 0.0L));
    st.edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double shapmax = static_cast<double>(model.numeric_or("SHAPMAX", 0.0L));

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "MSS model requires PB > 0 (got {})", pb_ld);
    }
    st.pb = static_cast<double>(pb_ld * 86400.0L);
    const double eccentricity = static_cast<double>(model.numeric_or("ECC", 0.0L));
    const double a1 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double omega_deg = static_cast<double>(model.numeric_or("OM", 0.0L));

    // Mean motion and the Wex secular coefficients: the eccentricity-based
    // evolution rates ξ = A1DOT/an, κκ = OMDOT/(an·(180/π)·year_s).
    st.an = 2.0 * M_PI / st.pb;
    const double ecc0 = eccentricity;
    const double x0 = a1;
    const double omega0 = omega_deg / rad;
    const double kk = omdot_in / st.an / (rad * 365.25 * 86400.0);
    const double xi = xdot / st.an;
    st.m2 = am2 * sunmass;

    // Time since T0 (seconds), orbit count with the PBDOT quadratic term,
    // and the eccentricity evolution e = ECC + EDOT·tt0 + ½·E2DOT·tt0².
    st.tt0 = static_cast<double>((bbat.days - model.numeric_or("T0", 0.0L)) * 86400.0L);
    const double orbits = st.tt0 / st.pb - 0.5 * st.pbdot * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);
    st.ecc = ecc0 + st.edot * st.tt0 + 0.5 * e2dot * st.tt0 * st.tt0;
    // DR/DTH are the DD delays Δr, Δθ (eccentricity corrections).
    st.er = st.ecc * (1.0 + dr);
    st.eth = st.ecc * (1.0 + dth);

    // Kepler iteration (1e-14 tolerance in MSSmodel.C).
    double u = st.phase + st.ecc * std::sin(st.phase) * (1 + st.ecc * std::cos(st.phase));
    double du;
    do {
        du = (st.phase - (u - st.ecc * std::sin(u))) / (1.0 - st.ecc * std::cos(u));
        u = u + du;
    } while (std::fabs(du) > 1.0e-14);
    st.u = u;

    // Eccentric anomaly u → true-anomaly difference ae = 2π·orbits + ν − φ
    // (the DD "ae" used as the secular evolution variable of x and ω).
    st.su = std::sin(u);
    st.cu = std::cos(u);
    st.onemecu = 1.0 - st.ecc * st.cu;
    const double cae = (st.cu - st.ecc) / st.onemecu;
    const double sae = std::sqrt(1.0 - std::pow(st.ecc, 2)) * st.su / st.onemecu;
    double ae = std::atan2(sae, cae);
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    st.ae = 2.0 * M_PI * orbits + ae - st.phase;
    ae = st.ae;

    // Second-order secular coefficients: ξ₂ = A2DOT·1e-20/an²,
    // ω₂ = OM2DOT·1e-20/an² (the built-in scaling is replicated).
    const double xii = 1e-20 * x2dot / st.an / st.an;
    const double oii = 1e-20 * om2dot / st.an / st.an;

    // Wex secular evolution: x and ω are polynomial in ae (NOT tt0 —
    // MSSmodel.C's defining change from plain DD).
    st.x = x0 + xi * ae + 0.5 * xii * std::pow(ae, 2);
    st.omega = omega0 + kk * ae + 0.5 * oii * std::pow(ae, 2.0);

    // Trig of omega and the Shapiro horizon factor (the same DD Eq. 26/27/57
    // pieces as plain DD, evaluated at the evolved ω).
    st.sw = std::sin(st.omega);
    st.cw = std::cos(st.omega);
    st.sqr1me2 = std::sqrt(1 - std::pow(st.ecc, 2));
    st.cume = st.cu - st.ecc;
    st.brace = st.onemecu - st.si * (st.sw * st.cume + st.sqr1me2 * st.cw * st.su);
    st.dlogbr = std::log(st.brace);

    // The SHAPMAX parametrisation (MSSmodel.C): shapparam = −log(brace')
    // with brace' = 1 − e·cos u − (sin ω (cos u − e) + √(1−e²) cos ω sin u)·sin i;
    // the delay adds −SHAPMAX·shapparam on top of the standard d2bar.
    st.shapparam =
        -std::log(1 - st.ecc * st.cu
                  - (std::sin(st.omega) * (st.cu - st.ecc)
                     + std::sqrt(1 - st.ecc * st.ecc) * std::cos(st.omega) * st.su)
                        * st.si);

    // The orbital-parallax term cpx (MSSmodel.C): subtracted as
    // −cpx·ORBPX (scaled 1/3.086e21) when ORBPX is set.
    const double so = std::sin(st.omega);
    const double co = std::cos(st.omega);
    st.cpx = 1e2 * 299792458.0 * st.x * st.x / 2.0
             * (1.0 / st.si / st.si - 0.5
                + 0.5 * st.ecc * st.ecc * (1 + so * so - 3 / st.si / st.si)
                - 2 * st.ecc * (1.0 / st.si / st.si - so * so) * (st.cu - st.ecc)
                + std::sqrt(1 - st.ecc * st.ecc) * std::sin(2 * st.omega)
                      * (st.ecc * st.su - 0.5 * std::sin(2 * st.u))
                + 0.5
                      * (std::cos(2 * st.omega)
                         + st.ecc * st.ecc * (1.0 / st.si / st.si + co * co))
                      * std::cos(2 * st.u));

    // NB: the delay-only intermediates (dre/drep/drepp/ds/da/d2bar/torb)
    // are computed in delay_seconds, not here — the derivative branch needs
    // only the shared state above.
    (void)a0;
    (void)b0;
    (void)shapmax;
    (void)orbpx;
    (void)gamma;
    return st;
}

} // namespace

long_double MSSModel::delay_seconds(const TimingContext& ctx) const
{
    const MssState st = compute_mss_state(ctx.model, ctx.cache.barycentric_arrival_time);
    // Delay-only parameters: the aberration amplitudes (A0/B0), the DD
    // eccentricity corrections (DR/DTH), the Shapiro amplitude SHAPMAX and
    // the orbital-parallax amplitude ORBPX (with its built-in 1/3.086e21).
    const double a0 = static_cast<double>(ctx.model.numeric_or("A0", 0.0L));
    const double b0 = static_cast<double>(ctx.model.numeric_or("B0", 0.0L));
    const double dr = static_cast<double>(ctx.model.numeric_or("DR", 0.0L));
    const double dth = static_cast<double>(ctx.model.numeric_or("DTH", 0.0L));
    const double shapmax = static_cast<double>(ctx.model.numeric_or("SHAPMAX", 0.0L));
    const double orbpx =
        static_cast<double>(ctx.model.numeric_or("ORBPX", 0.0L)) / 3.086e21;

    // DD equations 46-52 with the DR/DTH-corrected eccentricities:
    // α = x sin ω, β = x cos ω √(1−eth²), dre = α(cu − er) + (β + γ) su,
    // drep/drepp its phase derivatives.
    const double er = st.ecc * (1.0 + dr);
    const double eth = st.ecc * (1.0 + dth);
    const double alpha = st.x * st.sw;
    const double beta = st.x * std::sqrt(1 - std::pow(eth, 2)) * st.cw;
    const double bg = beta + st.gamma;
    const double dre = alpha * (st.cu - er) + bg * st.su;
    const double drep = -alpha * st.su + bg * st.cu;
    const double drepp = -alpha * st.cu - bg * st.su;
    const double anhat = st.an / st.onemecu;
    const double ds = -2.0 * st.m2 * st.dlogbr;
    const double da = a0 * (std::sin(st.omega + st.ae) + st.ecc * st.sw)
                      + b0 * (std::cos(st.omega + st.ae) + st.ecc * st.cw);

    // DD Eq. 42: d2bar = dre·[1 − anhat·drep + anhat²(drep² + ½·dre·drepp
    // − ½·e·su·dre·drep/onemecu)] + ds + da, then the SHAPMAX and ORBPX
    // subtractions.
    const double d2bar =
        dre
            * (1 - anhat * drep
               + (std::pow(anhat, 2))
                     * (std::pow(drep, 2) + 0.5 * dre * drepp
                        - 0.5 * st.ecc * st.su * dre * drep / st.onemecu))
        + ds + da;
    double torb = -d2bar;
    torb -= shapmax * st.shapparam;
    if (orbpx != 0) {
        torb -= st.cpx * orbpx;
    }
    return static_cast<long_double>(torb);
}

long_double MSSModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // MSSmodel.C:242-266 partials on the shared prelude. The C* names are
    // the DD Eq. 62a-62k partial-derivative building blocks:
    //   csigma (∂dre/∂phase), ce (∂/∂e), cx (∂/∂x), comega (∂/∂ω),
    //   cm2 = −2 log(brace) (∂ds/∂m2).
    const MssState st = compute_mss_state(ctx.model, ctx.cache.barycentric_arrival_time);
    constexpr double kSunMass = 4.925490947e-6;

    const double csigma =
        st.x * (-st.sw * st.su + st.sqr1me2 * st.cw * st.cu) / st.onemecu;
    const double ce =
        st.su * csigma - st.x * st.sw - st.ecc * st.x * st.cw * st.su / st.sqr1me2;
    const double cx = st.sw * st.cume + st.sqr1me2 * st.cw * st.su;
    const double comega = st.x * (st.cw * st.cume - st.sqr1me2 * st.sw * st.su);
    const double cm2 = -2 * st.dlogbr;

    // ∂/∂A1, ∂/∂ECC, ∂/∂OM: the core DD partials (x, e, ω at the TOA).
    if (canonical_name == "A1")
        return cx;
    if (canonical_name == "ECC")
        return ce;
    if (canonical_name == "OM")
        return comega;
    // ∂/∂OMDOT: ω = ω0 + kk·ae + … with kk ∝ OMDOT → comega·ae/an.
    if (canonical_name == "OMDOT")
        return comega * st.ae / st.an;
    // ∂/∂PB: mean motion 2π/PB → phase partial · an·tt0/PB.
    if (canonical_name == "PB")
        return -csigma * st.an * 86400.0 * st.tt0 / (st.pb * 86400.0);
    // ∂/∂T0: T0 shifts tt0 by −86400 s → csigma·an·SECDAY.
    if (canonical_name == "T0")
        return -csigma * st.an * 86400.0;
    // ∂/∂A1DOT: x = x0 + ξ·ae with ξ = A1DOT/an → cx·ae/an.
    if (canonical_name == "A1DOT")
        return cx * st.ae / st.an;
    // ∂/∂PBDOT: the quadratic orbit-count term → half the PB partial · tt0.
    if (canonical_name == "PBDOT")
        return 0.5 * st.tt0 * (-csigma * st.an * 86400.0 * st.tt0 / (st.pb * 86400.0));
    // ∂/∂A2DOT: the quadratic secular x term (built-in 1e-20 scaling) →
    // ½·cx·(ae/an)²·1e-20.
    if (canonical_name == "A2DOT")
        return 1e-20 * 0.5 * cx * st.ae / st.an * st.ae / st.an;
    // ∂/∂OM2DOT: the quadratic secular ω term → ½·comega·(ae/an)²·1e-20.
    if (canonical_name == "OM2DOT")
        return 1e-20 * 0.5 * comega * st.ae / st.an * st.ae / st.an;
    // ∂/∂SHAPMAX: the delay has −SHAPMAX·shapparam → shapparam.
    if (canonical_name == "SHAPMAX")
        return st.shapparam;
    // ∂/∂M2: Shapiro partial cm2 scaled by SUNMASS (M2 in solar masses).
    if (canonical_name == "M2")
        return cm2 * kSunMass;
    // ∂/∂EDOT and ∂/∂E2DOT: e = ECC + EDOT·tt0 + ½·E2DOT·tt0² → ce·tt0 and
    // ½·ce·tt0²·1e-20.
    if (canonical_name == "EDOT")
        return ce * st.tt0;
    if (canonical_name == "E2DOT")
        return 1e-20 * 0.5 * ce * st.tt0 * st.tt0;
    // ∂/∂ORBPX: the delay has −cpx·ORBPX (ORBPX scaled 1/3.086e21) → cpx/3.086e21.
    if (canonical_name == "ORBPX")
        return 1. / 3.086e21 * st.cpx;
    return 0.0L;
}

} // namespace phametron
