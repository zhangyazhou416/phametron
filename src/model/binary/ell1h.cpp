// ELL1H binary orbit model — faithful port of TEMPO2 ELL1Hmodel.C: the
// ELL1 orbit with the FW10 harmonic Shapiro parametrisation in four modes
// (see ell1h.hpp). double precision, like the original.
//
// The delay and the derivative branch (ELL1Hmodel.C:234-303) share the
// per-TOA prelude through compute_ell1h_state; the Shapiro machinery
// (calcDH, FW10 mode selection) is verbatim.
//
// Reference: Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/ell1h.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

// TEMPO2 ELL1Hmodel.C calcDH. sel = 0: the Shapiro delay sum (the delay
// path); sel = 3/4: the H3/H4 partial derivatives. double precision and
// expression order verbatim (ELL1Hmodel.C:330-393).
double calc_dh(double ae, double h3, double h4, int nharm, int sel)
{
    const double s = h4 / h3;
    const double first_h3 = -4.0 / 3.0 * std::sin(3.0 * ae);
    double second_h3 = 0.0;
    const double first_h4 = std::cos(4.0 * ae);
    double second_h4 = 0.0;
    const double sd3 = -4.0 / 3.0 * h3 * std::sin(3.0 * ae);
    const double sd4 = h4 * std::cos(4.0 * ae);
    double sd5 = 0.0;

    double fs = s * std::sin(5.0 * ae) / 5.0;
    double dfsds = std::sin(5.0 * ae) / 5.0;
    double count;

    if (nharm > 5) {
        for (int even_ct = 6; even_ct <= nharm; even_ct += 2) {
            count = static_cast<double>(even_ct);
            fs += std::pow(-1.0, count / 2.0) / count * std::pow(s, count - 4.0)
                  * std::cos(count * ae);
            dfsds += std::pow(-1.0, count / 2.0) / count * std::pow(s, count - 5.0)
                     * std::cos(count * ae) * (count - 4.0);
        }
    }

    if (nharm > 6) {
        for (int odd_ct = 7; odd_ct <= nharm; odd_ct += 2) {
            count = static_cast<double>(odd_ct);
            fs += std::pow(-1.0, (count - 1.0) / 2.0) / count * std::pow(s, count - 4.0)
                  * std::sin(count * ae);
            dfsds += std::pow(-1.0, (count - 1.0) / 2.0) / count
                     * std::pow(s, count - 5.0) * std::sin(count * ae) * (count - 4.0);
        }
    }

    if (nharm > 4) {
        second_h3 = -4.0 * dfsds * s * s;
        second_h4 = 4.0 * (fs + dfsds * s);
        sd5 = 4.0 * h4 * fs;
    }

    if (sel == 3) {
        return first_h3 + second_h3;
    }
    if (sel == 4) {
        return first_h4 + second_h4;
    }
    return sd3 + sd4 + sd5;
}

// The per-TOA prelude shared by the delay and the derivative
// (ELL1Hmodel.C:34-232). Everything double, like the original.
struct Ell1hState {
    int mode = -1;          // FW10 mode: 0 H3 only, 1 H3+STIG, 2 H3+H4, 3 +NHARM
    int nharm = 4;          // harmonic count (modes 2/3)
    double h3 = 0.0;        // H3 — the Shapiro "r" harmonic amplitude (s)
    double h4 = 0.0;        // H4 — the Shapiro "s" harmonic amplitude (mode 2/3)
    double stig = 0.0;      // STIG — sin i in the FW10 parametrisation (mode 1)
    double si = 0.0;        // derived sin i (FW10 Eq. 22 for mode 1, Eq. 25 for 2/3)
    double m2 = 0.0;        // derived companion mass, TSUN units (FW10 Eq. 20/26)
    double pb = 0.0;        // orbital period, seconds
    double an = 0.0;        // mean motion 2π/PB, rad/s
    double tt0 = 0.0;       // time since TASC, seconds
    double phase = 0.0;     // orbital phase at the TOA, rad — also TrueAnom
    double x = 0.0;         // A1 + A1DOT*tt0 — projected semi-major axis, lt-s
    double brace = 0.0;     // Shapiro horizon factor 1 − si·sin(phase)
    double dlogbr = 0.0;    // log(brace)
    double true_anom = 0.0; // true anomaly ν (ELL1: ν = phase)
    double fs = 0.0;        // Shapiro denominator 1 + ζ² − 2ζ sin(ν)
    double lgf = 0.0;       // log(fs) — the FW10 harmonic log factor
    double lsc = 0.0;       // lgf + 2ζ sinν − ζ² cos(2ν) — mode-1 Shapiro shape
};

Ell1hState compute_ell1h_state(const TimingModel& model, const MJD& bbat)
{
    Ell1hState st;
    const double a0 = 0.0;
    const double b0 = 0.0;
    (void)a0;
    (void)b0;

    const ParameterValue* h3_param = model.find_parameter("H3");
    if (h3_param == nullptr || !h3_param->is_set) {
        PHAMETRON_THROW(ParFileError, "cannot use the ELL1H model without H3");
    }
    st.h3 = static_cast<double>(h3_param->value);
    const ParameterValue* h4_param = model.find_parameter("H4");
    st.h4 = (h4_param != nullptr && h4_param->is_set)
                ? static_cast<double>(h4_param->value)
                : 0.0;

    // FW10 mode selection, ELL1Hmodel.C verbatim (H4/NHARM/STIG precedence).
    int nharm = 4;
    if (h4_param != nullptr && h4_param->is_set) {
        if (model.find_parameter("NHARM") != nullptr
            && model.find_parameter("NHARM")->is_set) {
            nharm = static_cast<int>(model.find_parameter("NHARM")->value);
            st.mode = nharm > 4 ? 3 : 2;
        }
        if (model.find_parameter("STIG") != nullptr
            && model.find_parameter("STIG")->is_set) {
            PHAMETRON_LOG_WARN("model.binary",
                               "you specified both H4 and STIG — ignoring STIG "
                               "and performing the approximate H4 fit instead");
        }
        st.mode = 2;
    } else {
        if (model.find_parameter("NHARM") != nullptr
            && model.find_parameter("NHARM")->is_set) {
            PHAMETRON_LOG_WARN("model.binary",
                               "ELL1H — cannot use NHARM without H4; reverting "
                               "to H3 only and nharm=3");
        }
        const ParameterValue* stig_param = model.find_parameter("STIG");
        if (stig_param != nullptr && stig_param->is_set) {
            st.stig = static_cast<double>(stig_param->value);
            st.mode = 1;
        } else {
            st.mode = 0;
            nharm = 3;
        }
    }
    st.nharm = nharm;

    // si/m2 per mode (FW10 Eq. 22/20 for mode 1, Eq. 25/26 for modes 2/3).
    if (st.mode == 1) {
        st.si = 2.0 * st.stig / (1.0 + std::pow(st.stig, 2.0));
        st.m2 = st.h3 / std::pow(st.stig, 3.0);
        if (st.si > 1.0) {
            PHAMETRON_LOG_WARN("model.binary", "ELL1H: SINI > 1.0, setting to 1");
            st.si = 1.0;
        }
    } else if (st.mode == 2 || st.mode == 3) {
        st.si = 2.0 * st.h3 * st.h4 / (st.h3 * st.h3 + st.h4 * st.h4);
        st.m2 = std::pow(st.h3, 4.0) / std::pow(st.h4, 3.0);
        if (st.si > 1.0) {
            PHAMETRON_LOG_WARN("model.binary", "ELL1H: SINI > 1.0, setting to 1");
            st.si = 1.0;
        }
    }
    // mode 0: Shapiro delay from H3 alone (ds in the caller); si/m2 unused.

    const ParameterValue* pb_param = model.find_parameter("PB");
    if (pb_param == nullptr || !pb_param->is_set) {
        PHAMETRON_THROW(ParFileError, "ELL1H model requires PB > 0");
    }
    st.pb = static_cast<double>(pb_param->value * 86400.0L);
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    st.an = 2.0 * M_PI / st.pb;

    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));
    const double eps1dot = static_cast<double>(model.numeric_or("EPS1DOT", 0.0L));
    const double eps2dot = static_cast<double>(model.numeric_or("EPS2DOT", 0.0L));

    const double ct = static_cast<double>(bbat.days);
    st.tt0 = (ct - t0asc) * 86400.0;
    const double orbits =
        st.tt0 / st.pb - 0.5 * (pbdot + xpbdot) * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    st.x = x0 + xdot * st.tt0;
    const double e1 = eps1 + eps1dot * st.tt0;
    const double e2 = eps2 + eps2dot * st.tt0;
    const double dre =
        st.x
        * (std::sin(st.phase)
           - 0.5 * (e1 * std::cos(2.0 * st.phase) - e2 * std::sin(2.0 * st.phase)));
    const double drep = st.x * std::cos(st.phase);
    const double drepp = -st.x * std::sin(st.phase);

    st.brace = 1.0 - st.si * std::sin(st.phase);
    st.dlogbr = std::log(st.brace);

    // TrueAnom = phase (the general Kepler expressions are commented out in
    // ELL1Hmodel.C — ELL1 assumes negligible eccentricity).
    st.true_anom = st.phase;
    st.fs = 1.0 + st.stig * st.stig - 2.0 * st.stig * std::sin(st.true_anom);
    st.lgf = std::log(st.fs);
    st.lsc = st.lgf + 2.0 * st.stig * std::sin(st.true_anom)
             - st.stig * st.stig * std::cos(2.0 * st.true_anom);

    (void)dre;
    (void)drep;
    (void)drepp;
    return st;
}

} // namespace

long_double ELL1HModel::delay_seconds(const TimingContext& ctx) const
{
    const Ell1hState st =
        compute_ell1h_state(ctx.model, ctx.cache.barycentric_arrival_time);

    double ds;
    if (st.mode == 0) {
        ds = -4.0 / 3.0 * st.h3 * std::sin(3.0 * st.true_anom);
    } else if (st.mode == 1) {
        ds = -2.0 * st.m2 * st.lsc;
    } else {
        ds = calc_dh(st.true_anom, st.h3, st.h4, st.nharm, 0);
    }

    const double da = 0.0; // aberration not implemented (ELL1Hmodel.C a0=b0=0)

    const double pbdot = static_cast<double>(ctx.model.numeric_or("PBDOT", 0.0L));
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(ctx.model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(ctx.model.numeric_or("EPS2", 0.0L));
    const double eps1dot = static_cast<double>(ctx.model.numeric_or("EPS1DOT", 0.0L));
    const double eps2dot = static_cast<double>(ctx.model.numeric_or("EPS2DOT", 0.0L));
    const double e1 = eps1 + eps1dot * st.tt0;
    const double e2 = eps2 + eps2dot * st.tt0;
    const double orbits =
        st.tt0 / st.pb - 0.5 * (pbdot + xpbdot) * std::pow(st.tt0 / st.pb, 2);
    (void)orbits;
    const double dre =
        st.x
        * (std::sin(st.phase)
           - 0.5 * (e1 * std::cos(2.0 * st.phase) - e2 * std::sin(2.0 * st.phase)));
    const double drep = st.x * std::cos(st.phase);
    const double drepp = -st.x * std::sin(st.phase);

    const double d2bar = dre
                             * (1.0 - st.an * drep + std::pow(st.an * drep, 2)
                                + 0.5 * std::pow(st.an, 2) * dre * drepp)
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

long_double ELL1HModel::delay_derivative_seconds(const TimingContext& ctx,
                                                 const std::string& canonical_name) const
{
    // ELL1Hmodel.C:234-303 partials on the shared prelude. ELL1H is the
    // ELL1 orbit (negligible eccentricity: phase = orbital phase directly)
    // with the FW10 harmonic Shapiro parametrisation in four modes.
    const Ell1hState st =
        compute_ell1h_state(ctx.model, ctx.cache.barycentric_arrival_time);

    // ELL1 partial-derivative building blocks:
    //   csigma = x cos φ     (∂dre/∂phase)
    //   cx     = sin φ       (∂dre/∂x)
    //   ceps1  = −½ x cos 2φ (∂dre/∂EPS1)
    //   ceps2  =  ½ x sin 2φ (∂dre/∂EPS2)
    //   cm2    = −2 log(brace) (∂ds/∂m2)
    //   csi    = 2 m2 sin φ / brace (∂ds/∂sin i)
    constexpr double kSunMass = 4.925490947e-6;
    const double csigma = st.x * std::cos(st.phase);
    const double cx = std::sin(st.phase);
    const double ceps1 = -0.5 * st.x * std::cos(2.0 * st.phase);
    const double ceps2 = 0.5 * st.x * std::sin(2.0 * st.phase);
    const double cm2 = -2 * st.dlogbr;
    const double csi = 2 * st.m2 * std::sin(st.phase) / st.brace;

    // ∂/∂PB: mean motion 2π/PB → csigma scaled by an·tt0/PB.
    if (canonical_name == "PB")
        return -csigma * st.an * 86400.0 * st.tt0 / (st.pb * 86400.0);
    // ∂/∂A1: cx.
    if (canonical_name == "A1")
        return cx;
    // ∂/∂EPS1, ∂/∂EPS2: the Laplace-Lagrange eccentricity partials.
    if (canonical_name == "EPS1")
        return ceps1;
    if (canonical_name == "EPS2")
        return ceps2;
    // ∂/∂TASC: shifting TASC moves tt0 by −86400 s → csigma·an·SECDAY.
    if (canonical_name == "TASC")
        return -csigma * st.an * 86400.0;
    // ∂/∂EPS1DOT, ∂/∂EPS2DOT: e1/e2 = EPS + EPSDOT·tt0 → partial · tt0.
    if (canonical_name == "EPS1DOT")
        return ceps1 * st.tt0;
    if (canonical_name == "EPS2DOT")
        return ceps2 * st.tt0;
    // ∂/∂PBDOT: quadratic orbit-count term → half the PB partial · tt0.
    if (canonical_name == "PBDOT")
        return 0.5 * st.tt0 * (-csigma * st.an * 86400.0 * st.tt0 / (st.pb * 86400.0));
    // ∂/∂A1DOT: x = A1 + A1DOT·tt0 → cx·tt0.
    if (canonical_name == "A1DOT")
        return cx * st.tt0;
    // ∂/∂SINI, ∂/∂M2: Shapiro partials (M2 scaled by SUNMASS).
    if (canonical_name == "SINI")
        return csi;
    if (canonical_name == "M2")
        return cm2 * kSunMass;
    // ∂/∂STIG (mode 1 only in practice): the FW10 H3/STIG parametrisation
    // partial — −2 m2/STIG·(1 − 3 lgf − (1 − STIG²)/fs) + 2 m2(4 sin ν −
    // STIG cos 2ν), with ν = TrueAnom and fs the Shapiro denominator.
    if (canonical_name == "STIG")
        return -2.0 * st.m2 / st.stig
                   * (1.0 - 3.0 * st.lgf - (1.0 - st.stig * st.stig) / st.fs)
               + 2.0 * st.m2
                     * (4.0 * std::sin(st.true_anom)
                        - st.stig * std::cos(2.0 * st.true_anom));
    // ∂/∂H3: mode-dependent (FW10):
    //   mode 0 (H3 only)       : −4/3 sin(3ν)
    //   mode 1 (H3 + STIG)     : −2 lsc / STIG³ (lsc = log(fs) + 2ζ sinν − ζ² cos2ν)
    //   mode 2 (H3 + H4)       : −4/3 sin(3ν)
    //   mode 3 (H3 + H4 + NHARM): calcDH(sel = 3) harmonic derivative
    if (canonical_name == "H3") {
        if (st.mode == 0 || st.mode == 2)
            return -4.0 / 3.0 * std::sin(3.0 * st.true_anom);
        if (st.mode == 1)
            return -2.0 * st.lsc / std::pow(st.stig, 3.0);
        if (st.mode == 3)
            return calc_dh(st.true_anom, st.h3, st.h4, st.nharm, 3);
        PHAMETRON_THROW(ParFileError, "ERROR in ELL1H. This really shouldn't happen.");
    }
    // ∂/∂H4: mode 2 → cos(4ν); otherwise the calcDH(sel = 4) harmonic
    // derivative (mode 3) — the reference's branch order.
    if (canonical_name == "H4") {
        if (st.mode == 2)
            return std::cos(4.0 * st.true_anom);
        return calc_dh(st.true_anom, st.h3, st.h4, st.nharm, 4);
    }
    return 0.0L;
}

} // namespace phametron
