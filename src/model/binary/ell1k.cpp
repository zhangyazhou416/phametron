// ELL1k binary orbit model — faithful port of TEMPO2 ELL1kmodel.C: the
// ELL1 orbit with secular rotation of the Laplace-Lagrange parameters.
// Key differences from ELL1 (all replicated):
//   - omdot is converted to rad/s: OMDOT * pi/(180*SECDAY*365.25)
//   - an = 2*pi/pb - omdot (the mean motion reduced by the periastron rate)
//   - EPS1DOT/EPS2DOT ignored; instead e1/e2 rotate by omdot*tt0:
//       e1 = eps1*cos(omdot*tt0) + eps2*sin(omdot*tt0)
//       e2 = eps2*cos(omdot*tt0) - eps1*sin(omdot*tt0)
//   - dre uses (cos(2*phase)+3) instead of cos(2*phase) — the ELL1k
//     variant of the Roemer term (ELL1kmodel.C verbatim)
// double precision.
//
// Reference: Lange et al. 2001 with the secular-rotation extension
// (the "k" variant used for e.g. J2051 cases with apsidal motion).

#include "phametron/model/binary/ell1k.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {
constexpr double kEll1kSolarMassTime = 4.925490947e-6;
} // namespace

namespace {

// Per-TOA prelude shared by the delay and the derivative (ELL1kmodel.C).
// Every member is a quantity of the ELL1k orbit evaluation at the current
// observation; the derivative branch reads them instead of re-deriving the
// orbit. double, like the original.
struct Ell1kState {
    double pb = 0.0;             // orbital period, seconds
    double pbdot = 0.0;          // orbital period derivative
    double omdot = 0.0;          // apsidal advance rate, rad/s (OMDOT in deg/yr
                                 // converted with pi/(180*SECDAY*365.25))
    double nb = 2.0 * M_PI / pb; // circular mean motion, rad/s
    double an = 0.0;             // mean motion reduced by the apsidal rate:
                                 // 2*pi/pb − omdot (the ELL1k "an")
    double si = 0.0;             // sin(i) clamped to <= 1
    double m2 = 0.0;             // companion mass in TEMPO2 TSUN units (am2*SUNMASS)
    double x = 0.0;              // A1 + A1DOT*tt0 — projected semi-major axis, lt-s
    double tt0 = 0.0;            // time since TASC, seconds
    double phase = 0.0;          // orbital phase at the TOA, rad [0, 2*pi)
    double e1 = 0.0;             // Laplace-Lagrange e1 rotated by omdot*tt0
    double e2 = 0.0;             // Laplace-Lagrange e2 rotated by omdot*tt0
    double brace = 0.0;          // Shapiro horizon factor 1 − sin(i)·sin(phase)
    double dlogbr = 0.0;         // log(brace)
};

Ell1kState compute_ell1k_state(const TimingModel& model, const MJD& bbat)
{
    Ell1kState st;
    const double a0 = 0.0;
    const double b0 = 0.0;

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "ELL1k model requires PB > 0 (got {})", pb_ld);
    }
    st.pb = static_cast<double>(pb_ld * 86400.0L);

    st.pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    // OMDOT in rad/s (ELL1kmodel.C converts with pi/(180*SECDAY*365.25)).
    // The apsidal rate replaces the plain 2π/PB mean motion via an below.
    const ParameterValue* omdot_param = model.find_parameter("OMDOT");
    if (omdot_param != nullptr && omdot_param->is_set) {
        st.omdot =
            static_cast<double>(omdot_param->value * M_PI / (180.0 * 86400.0 * 365.25));
    }

    // Circular mean motion nb = 2π/PB and the apsidally-corrected mean
    // motion an = nb − omdot (ELL1kmodel.C: the "k" variant's key change).
    st.nb = 2.0 * M_PI / st.pb;
    st.an = 2.0 * M_PI / st.pb - st.omdot;

    st.si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    if (st.si > 1.0) {
        PHAMETRON_LOG_WARN("model.binary", "ELL1k: SINI > 1.0, setting to 1");
        st.si = 1.0;
    }

    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    st.m2 = am2 * kEll1kSolarMassTime;
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));

    // Time since the time of ascending node TASC, seconds.
    const double ct = static_cast<double>(bbat.days);
    st.tt0 = (ct - t0asc) * 86400.0;
    // Orbit count: orbits = tt0/PB − ½·PBDOT·(tt0/PB)²; the phase is its
    // fractional part times 2π.
    const double orbits =
        st.tt0 / st.pb - 0.5 * (st.pbdot + xpbdot) * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    st.x = x0 + xdot * st.tt0;

    // Secular rotation of the Laplace-Lagrange parameters (EPS1DOT/EPS2DOT
    // are overridden — ELL1kmodel.C verbatim): the eccentricity vector
    // (e1, e2) rotates rigidly by the apsidal angle omdot*tt0.
    st.e1 = eps1 * std::cos(st.omdot * st.tt0) + eps2 * std::sin(st.omdot * st.tt0);
    st.e2 = eps2 * std::cos(st.omdot * st.tt0) - eps1 * std::sin(st.omdot * st.tt0);

    // Shapiro horizon factor and its log (the delay's ds = −2·m2·log(brace)).
    st.brace = 1.0 - st.si * std::sin(st.phase);
    st.dlogbr = std::log(st.brace);
    (void)a0;
    (void)b0;
    return st;
}

} // namespace

long_double ELL1kModel::delay_seconds(const TimingContext& ctx) const
{
    const Ell1kState st =
        compute_ell1k_state(ctx.model, ctx.cache.barycentric_arrival_time);
    // Aberration terms are zero in ELL1kmodel.C (a0 = b0 = 0).
    constexpr double a0 = 0.0;
    constexpr double b0 = 0.0;

    // Roemer delay with the ELL1k variant: the (cos(2φ) + 3) factor instead
    // of the plain ELL1 cos(2φ) (ELL1kmodel.C verbatim).
    const double dre = st.x
                       * (std::sin(st.phase)
                          - 0.5
                                * (st.e1 * (std::cos(2.0 * st.phase) + 3.0)
                                   - st.e2 * std::sin(2.0 * st.phase)));
    // First/second derivatives of the Roemer term w.r.t. time (t units of
    // the an-scaled orbit: drep = x cos φ, drepp = −x sin φ), the Shapiro
    // delay ds = −2 m2 log(brace), and the (zero) aberration term.
    const double drep = st.x * std::cos(st.phase);
    const double drepp = -st.x * std::sin(st.phase);
    const double ds = -2.0 * st.m2 * st.dlogbr;
    const double da = a0 * std::sin(st.phase) + b0 * std::cos(st.phase);

    // ELL1 delay formula: d2bar = dre·[1 − an·drep + (an·drep)² + ½·an²·dre·drepp]
    // + ds + da; the orbit delay is torb = −d2bar.
    const double d2bar = dre
                             * (1.0 - st.an * drep + std::pow(st.an * drep, 2)
                                + 0.5 * std::pow(st.an, 2) * dre * drepp)
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

long_double ELL1kModel::delay_derivative_seconds(const TimingContext& ctx,
                                                 const std::string& canonical_name) const
{
    // ELL1kmodel.C:151-178 partials on the shared prelude. The C* names are
    // the reference's partial-derivative building blocks:
    //   Csigma = x cos φ     (∂dre/∂phase)
    //   Cx     = sin φ       (∂dre/∂x)
    //   Ceps1/Ceps2          (∂dre/∂EPS1, ∂dre/∂EPS2 — rotated by omdot·tt0)
    //   Cm2    = −2 log(brace) (∂ds/∂m2)
    //   Csi    = 2 m2 sin φ / brace (∂ds/∂sin i)
    const Ell1kState st =
        compute_ell1k_state(ctx.model, ctx.cache.barycentric_arrival_time);
    constexpr double kSunMass = 4.925490947e-6;

    const double csigma = st.x * std::cos(st.phase);
    const double cx = std::sin(st.phase);
    const double ceps1 = -0.5 * st.x
                         * ((std::cos(2.0 * st.phase) + 3.0) * std::cos(st.omdot * st.tt0)
                            + std::sin(2.0 * st.phase) * std::sin(st.omdot * st.tt0));
    const double ceps2 = -0.5 * st.x
                         * ((std::cos(2.0 * st.phase) + 3.0) * std::sin(st.omdot * st.tt0)
                            - std::sin(2.0 * st.phase) * std::cos(st.omdot * st.tt0));
    const double cm2 = -2 * st.dlogbr;
    const double csi = 2 * st.m2 * std::sin(st.phase) / st.brace;
    const double comdot =
        -0.5 * st.x
        * ((std::cos(2.0 * st.phase) + 3.0) * st.e2 + std::sin(2.0 * st.phase) * st.e1)
        * st.tt0;

    // ∂/∂PB: the mean motion 2π/PB depends on PB, so the phase term gets
    // Csigma·nb·tt0/PB (the reference's SECDAY factors cancel the seconds).
    if (canonical_name == "PB")
        return -csigma * st.nb * 86400.0 * st.tt0 / (st.pb * 86400.0);
    // ∂/∂A1: Cx (the Roemer term is linear in x).
    if (canonical_name == "A1")
        return cx;
    // ∂/∂EPS1 / ∂/∂EPS2: the rotated Laplace-Lagrange partials.
    if (canonical_name == "EPS1")
        return ceps1;
    if (canonical_name == "EPS2")
        return ceps2;
    // ∂/∂TASC: shifting TASC moves tt0 by −86400 s → Csigma·nb·SECDAY.
    if (canonical_name == "TASC")
        return -csigma * st.nb * 86400.0;
    // ∂/∂EPS1DOT / ∂/∂EPS2DOT: the reference ignores the EPS*DOT terms in
    // the delay (they are overridden by the rotation) but still returns the
    // EPS partial scaled by tt0 (ELL1kmodel.C verbatim).
    if (canonical_name == "EPS1DOT")
        return ceps1 * st.tt0;
    if (canonical_name == "EPS2DOT")
        return ceps2 * st.tt0;
    // ∂/∂PBDOT: half the PB partial times tt0 (the quadratic term in the
    // orbit count).
    if (canonical_name == "PBDOT")
        return 0.5 * st.tt0 * (-csigma * st.nb * 86400.0 * st.tt0 / (st.pb * 86400.0));
    // ∂/∂A1DOT: x = A1 + A1DOT·tt0 → A1 partial · tt0.
    if (canonical_name == "A1DOT")
        return cx * st.tt0;
    // ∂/∂SINI and ∂/∂M2: Shapiro partials (Csi, Cm2·SUNMASS with M2 in
    // solar masses in the par).
    if (canonical_name == "SINI")
        return csi;
    if (canonical_name == "M2")
        return cm2 * kSunMass;
    // ∂/∂OMDOT: the apsidal rate enters the phase through an = 2π/PB − OMDOT
    // and rotates e1/e2; Comdot carries the combined derivative.
    if (canonical_name == "OMDOT")
        return comdot;
    return 0.0L;
}

} // namespace phametron
