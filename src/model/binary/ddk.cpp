// DDK binary orbit model — faithful port of TEMPO2 DDKmodel.C: DD with the
// Kopeikin corrections. The delay path below the apparent-parameter update
// is the DD core; the Kopeikin block (apparent inclination/orbit/parallax
// terms) runs before it and needs the per-TOA psrPos/earth_ssb, hence the
// TimingContext interface. double precision, expression order verbatim.
//
// The delay and the derivative branch (DDKmodel.C:276-308, including the
// Kopeikin partials added by IHS 2023, translated from tempo's bnryddk.f)
// share the per-TOA prelude through compute_ddk_state.
//
// Reference: Kopeikin 1995, ApJ 439, L5 (annual-orbital parallax);
// Kopeikin 1996, ApJ 467, L93 (apparent parameters with proper motion).

#include "phametron/model/binary/ddk.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

// Per-TOA prelude shared by the delay and the derivative.
struct DDKState {
    double pb = 0.0;           // orbital period, seconds
    double an = 0.0;           // mean motion 2π/PB, rad/s
    double k = 0.0;            // OMDOT-derived periastron advance per orbit
    double m2 = 0.0;           // companion mass, TSUN units (M2·SUNMASS)
    double tt0 = 0.0;          // time since T0, seconds
    double gamma = 0.0;        // Einstein delay, s
    double omz = 0.0;          // apparent ω (rad) — K96 Eq. 9 + K95 Eq. 19
    double asi = 0.0;          // apparent x (K96 Eq. 8 + K95 Eq. 18)
    double ecc = 0.0;          // ECC + EDOT·tt0
    double si = 0.0;           // sin(KIN) after the parallax correction (Eq. 19)
    double ci = 0.0;           // cos(KIN)
    double sin_omega = 0.0;    // KOM at epoch (sin)
    double cos_omega = 0.0;    // KOM at epoch (cos)
    double pmra_rads = 0.0;    // PMRA in rad/s
    double pmdec_rads = 0.0;   // PMDEC in rad/s
    double dpara = 0.0;        // PX converted to radians
    double sini_evolved = 0.0; // sin(ki + ki_dot*tt0) — Eq. 9's divisor
    double tani = 0.0;         // tan(i) (evolved) — Eq. 8's denominator
    double xpr = 0.0;          // annual-orbital-parallax x-component (K95 Eqs. 15-16)
    double ypr = 0.0;          // annual-orbital-parallax y-component
    double ecc_u = 0.0;        // eccentric anomaly helper (unused placeholder)
    double phase = 0.0;        // mean anomaly at the TOA, rad
    double u = 0.0;            // eccentric anomaly (Kepler solution), rad
    double su = 0.0;           // sin u
    double cu = 0.0;           // cos u
    double onemecu = 0.0;      // 1 − e·cos u
    double cae = 0.0;          // cos of the true-anomaly term (cu−e)/onemecu
    double sae = 0.0;          // sin of the true-anomaly term √(1−e²)su/onemecu
    double ae = 0.0;           // 2π·orbits + atan2 term − phase
    double omega = 0.0;        // ω = omz + k·ae (rad)
    double sw = 0.0;           // sin ω
    double cw = 0.0;           // cos ω
    double er = 0.0;           // e·(1 + dr) — dr = 0 in DDK
    double sqr1me2 = 0.0;      // sqrt(1 − e²)
    double cume = 0.0;         // cos u − e
    double brace = 0.0;        // Shapiro horizon factor
    double dlogbr = 0.0;       // log(brace)
};

DDKState compute_ddk_state(const TimingModel& model, const ToaCache& cache)
{
    DDKState st;
    const MJD bbat = cache.barycentric_arrival_time;

    constexpr double pxconv = 1.74532925199432958E-2 / 3600.0e3; // mas -> rad
    constexpr double sunmass = 4.925490947e-6;
    constexpr double rad2deg = 180.0 / M_PI;
    constexpr double kaultsc = 499.00478364; // TEMPO2 AULTSC

    const double dr = 0.0; // "WHAT SHOULD THESE BE SET TO?" — zero in DDKmodel.C
    const double dth = 0.0;

    // KOM: longitude of the ascending node; KIN: inclination angle.
    const double kom_deg = static_cast<double>(model.numeric_or("KOM", 0.0L));
    const double kin_deg = static_cast<double>(model.numeric_or("KIN", 0.0L));
    st.sin_omega = std::sin(kom_deg * M_PI / 180.0);
    st.cos_omega = std::cos(kom_deg * M_PI / 180.0);
    const double ki = kin_deg * M_PI / 180.0;
    double si = std::sin(ki);
    st.ci = std::cos(ki);

    // Proper motion in rad/s.
    st.pmra_rads = static_cast<double>(model.numeric_or("PMRA", 0.0L)) * M_PI
                   / (180.0 * 3600.0e3) / (365.25 * 86400.0);
    st.pmdec_rads = static_cast<double>(model.numeric_or("PMDEC", 0.0L)) * M_PI
                    / (180.0 * 3600.0e3) / (365.25 * 86400.0);

    const ParameterValue* px = model.find_parameter("PX");
    if (px != nullptr && px->is_set) {
        st.dpara = static_cast<double>(px->value) * pxconv;
    }

    // Pulsar direction from the per-TOA psrPos (DDKmodel.C reads
    // obsn.psrPos, PM-propagated — cache.psr_position here).
    const double sin_delta = cache.psr_position[2];
    const double cos_delta = std::cos(std::asin(sin_delta));
    const double sin_alpha = cache.psr_position[1] / cos_delta;
    const double cos_alpha = cache.psr_position[0] / cos_delta;

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "DDK model requires PB > 0 (got {})", pb_ld);
    }
    st.pb = static_cast<double>(pb_ld * 86400.0L);
    st.an = 2.0 * M_PI / st.pb;
    st.k = static_cast<double>(model.numeric_or("OMDOT", 0.0L))
           / (rad2deg * 365.25 * 86400.0 * st.an);

    st.m2 = static_cast<double>(model.numeric_or("M2", 0.0L)) * sunmass;
    const double t0 = static_cast<double>(model.numeric_or("T0", 0.0L));
    const double ct = static_cast<double>(bbat.days);
    st.tt0 = (ct - t0) * 86400.0;

    st.gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));
    const double a0 = 0.0; // "WHAT SHOULD THIS BE SET TO?"
    const double b0 = 0.0;

    // NB: DDKmodel.C converts OM to radians HERE (omz = OM*pi/180) unlike
    // DDmodel.C (which keeps degrees and divides by rad2deg later).
    st.omz = static_cast<double>(model.numeric_or("OM", 0.0L)) * M_PI / 180.0;

    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double xpbdot = static_cast<double>(model.numeric_or("XPBDOT", 0.0L));

    st.asi = static_cast<double>(model.numeric_or("A1", 0.0L)) + xdot * st.tt0;
    st.ecc = static_cast<double>(model.numeric_or("ECC", 0.0L)) + edot * st.tt0;
    const double er = st.ecc * (1.0 + dr);
    st.er = er;
    const double eth = st.ecc * (1.0 + dth);

    // Kopeikin 1996 Eq. 10: apparent inclination change rate.
    // NOTE: DDKmodel.C keeps TWO inclination variables — si = sin(KIN) at
    // the epoch (used by the parallax term, Eq. 19) and sini = sin(ki +
    // ki_dot*tt0) (used by Eq. 9's omz correction). Same for sin_omega/
    // cos_omega: they stay at the KOM (epoch-0) values.
    const double ki_dot = -st.pmra_rads * st.sin_omega + st.pmdec_rads * st.cos_omega;
    double ki_now = ki;
    ki_now += ki_dot * st.tt0;
    st.sini_evolved = std::sin(ki_now);
    const double cosi = std::cos(ki_now);
    st.tani = st.sini_evolved / cosi;

    // Kopeikin 1996 Eq. 8: apparent projected semi-major axis.
    st.asi += (st.asi * ki_dot / st.tani) * st.tt0;
    // Kopeikin 1996 Eq. 9: apparent longitude of periastron — divided by
    // the EVOLVED sini (DDKmodel.C computes sini = sin(ki + ki_dot*tt0)
    // before this line).
    st.omz += (st.pmra_rads * st.cos_omega + st.pmdec_rads * st.sin_omega)
              / st.sini_evolved * st.tt0;

    // Annual-orbital parallax (Kopeikin 1995 Eq. 15/16 with earth_ssb).
    const double delta_i0 = -cache.earth_ssb[0] / kaultsc * sin_alpha
                            + cache.earth_ssb[1] / kaultsc * cos_alpha;
    const double delta_j0 = -cache.earth_ssb[0] / kaultsc * sin_delta * cos_alpha
                            - cache.earth_ssb[1] / kaultsc * sin_delta * sin_alpha
                            + cache.earth_ssb[2] / kaultsc * cos_delta;

    st.xpr = delta_i0 * st.sin_omega - delta_j0 * st.cos_omega;
    st.ypr = delta_i0 * st.cos_omega + delta_j0 * st.sin_omega;

    // Kopeikin 1995 Eq. 18/19: apparent x/si/omega corrections. Eq. 19's
    // si is the EPOCH sin(KIN) (see above); Eq. 9's divisor is the evolved
    // sini (done above).
    st.asi += st.asi / st.tani * st.dpara * st.xpr;
    si += st.ci * st.dpara * st.xpr;
    st.omz -= 1.0 / st.sini_evolved * st.dpara * st.ypr;
    st.si = si;

    // Continue as for the DD model with the updated apparent parameters.
    const double orbits =
        st.tt0 / st.pb - 0.5 * (pbdot + xpbdot) * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    double u =
        st.phase + st.ecc * std::sin(st.phase) * (1.0 + st.ecc * std::cos(st.phase));
    double du;
    do {
        du = (st.phase - (u - st.ecc * std::sin(u))) / (1.0 - st.ecc * std::cos(u));
        u = u + du;
    } while (std::fabs(du) > 1.0e-12);
    st.u = u;

    st.su = std::sin(u);
    st.cu = std::cos(u);
    st.onemecu = 1.0 - st.ecc * st.cu;
    st.cae = (st.cu - st.ecc) / st.onemecu;
    st.sae = std::sqrt(1.0 - std::pow(st.ecc, 2)) * st.su / st.onemecu;
    double ae = std::atan2(st.sae, st.cae);
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    st.ae = 2.0 * M_PI * orbits + ae - st.phase;
    st.omega = st.omz + st.k * st.ae;
    st.sw = std::sin(st.omega);
    st.cw = std::cos(st.omega);
    const double alpha = st.asi * st.sw;
    const double beta = st.asi * std::sqrt(1 - std::pow(eth, 2)) * st.cw;
    const double bg = beta + st.gamma;
    const double dre = alpha * (st.cu - er) + bg * st.su;
    const double drep = -alpha * st.su + bg * st.cu;
    const double drepp = -alpha * st.cu - bg * st.su;
    const double anhat = st.an / st.onemecu;

    st.sqr1me2 = std::sqrt(1 - std::pow(st.ecc, 2));
    st.cume = st.cu - st.ecc;
    st.brace = st.onemecu - st.si * (st.sw * st.cume + st.sqr1me2 * st.cw * st.su);
    st.dlogbr = std::log(st.brace);
    const double ds = -2 * st.m2 * st.dlogbr;
    const double da = a0 * (std::sin(st.omega + st.ae) + st.ecc * st.sw)
                      + b0 * (std::cos(st.omega + st.ae) + st.ecc * st.cw);

    const double d2bar =
        dre
            * (1 - anhat * drep
               + (std::pow(anhat, 2))
                     * (std::pow(drep, 2) + 0.5 * dre * drepp
                        - 0.5 * st.ecc * st.su * dre * drep / st.onemecu))
        + ds + da;
    (void)d2bar;
    return st;
}

} // namespace

long_double DDKModel::delay_seconds(const TimingContext& ctx) const
{
    const DDKState st = compute_ddk_state(ctx.model, ctx.cache);
    const double dth = 0.0;
    const double a0 = 0.0;
    const double b0 = 0.0;
    const double eth = st.ecc * (1.0 + dth);
    const double alpha = st.asi * st.sw;
    const double beta = st.asi * std::sqrt(1 - std::pow(eth, 2)) * st.cw;
    const double bg = beta + st.gamma;
    const double dre = alpha * (st.cu - st.er) + bg * st.su;
    const double drep = -alpha * st.su + bg * st.cu;
    const double drepp = -alpha * st.cu - bg * st.su;
    const double anhat = st.an / st.onemecu;
    const double ds = -2 * st.m2 * st.dlogbr;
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

long_double DDKModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // DDKmodel.C:270-308 — the DD Eq. 62a-62k partials on the APPARENT
    // parameters (asi/omz/si after the Kopeikin 1996 proper-motion and
    // Kopeikin 1995 annual-orbital-parallax updates) plus the Kopeikin
    // partials added by IHS 2023 (translated from tempo's bnryddk.f).
    // `asi` here is the post-update apparent semi-major axis, and `si` the
    // EPOCH sin(KIN) after the Eq. 19 parallax correction — see compute_ddk_state.
    const DDKState s = compute_ddk_state(ctx.model, ctx.cache);
    constexpr double kSunMass = 4.925490947e-6;
    constexpr double kaultsc = 499.00478364;

    // DD Eq. 62a-62k partial-derivative building blocks evaluated on the
    // apparent parameters:
    //   csigma (∂dre/∂phase), ce (∂/∂e), cx (∂/∂x), comega (∂/∂ω),
    //   cgamma = sin u (∂/∂GAMMA), cm2 = −2 log(brace) (∂/∂m2),
    //   csi (∂/∂sin i).
    const double csigma = s.asi * (-s.sw * s.su + s.sqr1me2 * s.cw * s.cu) / s.onemecu;
    const double ce =
        s.su * csigma - s.asi * s.sw - s.ecc * s.asi * s.cw * s.su / s.sqr1me2;
    const double cx = s.sw * s.cume + s.sqr1me2 * s.cw * s.su;
    const double comega = s.asi * (s.cw * s.cume - s.sqr1me2 * s.sw * s.su);
    const double cgamma = s.su;
    const double cm2 = -2 * s.dlogbr;
    const double csi = 2 * s.m2 * (s.sw * s.cume + s.sqr1me2 * s.cw * s.su) / s.brace;

    // Kopeikin partials (Kopeikin 1995 Eq. 5-7, 17; IHS 2023):
    // the orbit-vector orientation derivatives used by the KIN/KOM columns.
    //   Qu, Ru  — orbital-plane coordinates (Eqs. 6, 7) times onemecu
    //   rp[3]   — unit orbit vector in the sky frame (Eq. 5) / a_p
    //   drp_di  — ∂rp/∂i,  drp_dO — ∂rp/∂Ω
    //   ap = asi/si — the semi-major axis in the orbit frame
    //   aopxvar — the annual-orbital-parallax term (Eq. 17) × sin i
    //   daopx_di/dO/dx — its partials; dmurp_di/dO/dx — the proper-motion
    //   parallax partials (mu = (PMRA, PMDEC, 0) in rad/s)
    const double qu = (s.cw * s.cae - s.sw * s.sae) * s.onemecu;
    const double ru = (s.sw * s.cae + s.cw * s.sae) * s.onemecu;

    const double rp[3] = { qu * s.cos_omega - ru * s.sin_omega * s.ci,
                           qu * s.sin_omega + ru * s.cos_omega * s.ci,
                           ru * s.si };
    const double drp_di[3] = { ru * s.sin_omega * s.si,
                               -ru * s.cos_omega * s.si,
                               ru * s.ci };
    const double drp_dO[3] = { -rp[1], rp[0], 0.0 };

    const double ap = s.asi / s.si;

    // Kopeikin 1995 Eq. 17: aopxvar is (the bracketed term) * sini.
    const double aopxvar = s.xpr * ru * s.ci - s.ypr * qu;
    const double aopx = ap * s.dpara * aopxvar;

    const double daopx_di = -s.asi * s.dpara * s.xpr * ru;
    const double daopx_dx = aopx / s.asi;
    const double daopx_dO = ap * s.dpara * (s.ypr * ru * s.ci + s.xpr * qu);

    // Proper-motion contributions to x and omega.
    const double mu[3] = { s.pmra_rads, s.pmdec_rads, 0.0 };
    const double dmurp_di =
        ap * (mu[0] * drp_di[0] + mu[1] * drp_di[1] + mu[2] * drp_di[2]) * s.tt0;
    const double dmurp_dO =
        ap * (mu[0] * drp_dO[0] + mu[1] * drp_dO[1] + mu[2] * drp_dO[2]) * s.tt0;
    const double dmurp_dx =
        (mu[0] * rp[0] + mu[1] * rp[1] + mu[2] * rp[2]) * s.tt0 / s.si;

    // ∂/∂PB: mean motion 2π/PB → csigma·an·tt0/PB.
    if (canonical_name == "PB")
        return -csigma * s.an * 86400.0 * s.tt0 / (s.pb * 86400.0);
    // ∂/∂A1: the DD x partial PLUS the parallax and proper-motion pieces
    // (Eq. 17's daopx_dx and the proper-motion dmurp_dx) — DDK's A1 column
    // is higher-order than plain DD.
    if (canonical_name == "A1")
        return cx + daopx_dx + dmurp_dx;
    if (canonical_name == "ECC")
        return ce;
    if (canonical_name == "OM")
        return comega;
    // ∂/∂OMDOT: periastron advance per orbit enters through ae / the
    // rad2deg·365.25·SECDAY conversion.
    if (canonical_name == "OMDOT")
        return s.ae * comega / (s.an * 360.0 / (2.0 * M_PI) * 365.25 * 86400.0);
    // ∂/∂T0: T0 shifts tt0 by −86400 s → csigma·an·SECDAY.
    if (canonical_name == "T0")
        return -csigma * s.an * 86400.0;
    // ∂/∂PBDOT: quadratic orbit-count term → half the PB partial · tt0.
    if (canonical_name == "PBDOT")
        return 0.5 * s.tt0 * (-csigma * s.an * 86400.0 * s.tt0 / (s.pb * 86400.0));
    // ∂/∂KIN: sin i = sin(KIN) enters the Shapiro partial csi via ci, plus
    // the Kopeikin inclination partials (orbit orientation + parallax).
    if (canonical_name == "KIN")
        return (s.ci * csi + daopx_di + dmurp_di);
    // ∂/∂KOM: the ascending node only enters through the Kopeikin partials.
    if (canonical_name == "KOM")
        return (daopx_dO + dmurp_dO);
    // ∂/∂GAMMA, ∂/∂M2: DD partials (M2 carries the SUNMASS scaling).
    if (canonical_name == "GAMMA")
        return cgamma;
    if (canonical_name == "M2")
        return cm2 * kSunMass;
    (void)kaultsc;
    return 0.0L;
}

} // namespace phametron
