// BTX binary orbit model — faithful port of TEMPO2 BTXmodel.C: the BT
// delay with the orbital frequency expanded as the FB0..FB19 polynomial.
// NB: PB/PBDOT/A1DOT/OMDOT are unused by BTX (the original comments them
// out); EDOT is zeroed. The delay's second term uses 2*pi*FB0 (not 2*pi/pb).
// double precision.
//
// The delay and the derivative branch (BTXmodel.C:136-173) share the
// per-TOA prelude through compute_btx_state; the FB_k partial is the
// recursive diff form with tt0/1e7.
//
// Reference: Blandford & Teukolsky 1976 with the FB polynomial extension.

#include "phametron/model/binary/btx.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {
// Number of FB coefficients the reference stores (TEMPO2 param_fb.aSize = 20
// → FB0..FB19); the loop below iterates j = 1..19 and reads "FB<j>".
constexpr int kMaxBtxFbIndex = 20;

// Per-TOA prelude shared by the delay and the derivative (BTXmodel.C).
// Every member is a quantity of the Blandford–Teukolsky orbit evaluation
// at the current observation; the derivative branch reads them instead of
// re-deriving the orbit. double, like the original.
struct BtxState {
    double tt0 = 0.0;   // time since T0, seconds
    double fb0 = 0.0;   // FB0: orbital frequency at T0 (Hz)
    double ecc = 0.0;   // eccentricity (EDOT zeroed in BTX)
    double asini = 0.0; // A1 + A1DOT*tt0: projected semi-major axis, lt-s
    double omega = 0.0; // longitude of periastron (rad) — OM + OMDOT*tt0
    double gamma = 0.0; // Einstein delay, s
    double phase = 0.0; // mean anomaly at the TOA (rad, [0, 2*pi))
    double bige = 0.0;  // eccentric anomaly E (Kepler solution), rad
    double tt = 0.0;    // 1 − e²
    double som = 0.0;   // sin(omega)
    double com = 0.0;   // cos(omega)
    double sbe = 0.0;   // sin(E)
    double cbe = 0.0;   // cos(E)
    double q = 0.0;     // the BT "q" term: α(cosE − e) + (β + γ) sinE (lt-s)
    double r = 0.0;     // the BT "r" term: −α sinE + β cosE (lt-s)
    double s = 0.0;     // 1 / (1 − e cosE) — the dτ/dE Jacobian
    double alpha = 0.0; // asini * sin(omega)
    double beta = 0.0;  // asini * cos(omega) * sqrt(1 − e²)
};

BtxState compute_btx_state(const TimingModel& model, const MJD& bbat)
{
    BtxState st;
    // FB0 is the orbital frequency at T0 — BTX cannot run without it.
    const ParameterValue* fb0 = model.find_parameter("FB0");
    if (fb0 == nullptr || !fb0->is_set) {
        PHAMETRON_THROW(ParFileError, "BTX model requires FB0 (orbital frequency)");
    }
    st.fb0 = static_cast<double>(fb0->value);

    // Time since the orbit epoch T0, seconds (BBAT — barycentric TOA).
    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    st.tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);

    // BTX zeroes EDOT (BTXmodel.C "edot = 0") but keeps the A1DOT term.
    const double edot = 0.0;
    st.ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * st.tt0);
    if (st.ecc < 0.0 || st.ecc > 1.0) {
        PHAMETRON_THROW(ParFileError,
                        "BTXmodel: problem with eccentricity = {}",
                        model.numeric_or("ECC", 0.0L));
    }

    // x = A1 + A1DOT*tt0 (projected semi-major axis at the TOA).
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    st.asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * st.tt0);
    // ω = (Ω + Ω̇·tt0/year_seconds) → radians (OM is in degrees).
    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    st.omega = static_cast<double>(
        (model.numeric_or("OM", 0.0L)
         + static_cast<long_double>(omdot * st.tt0 / (86400.0 * 365.25)))
        / (180.0 / M_PI));
    st.gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    // Orbital frequency polynomial: orbits = FB0*tt0 + Σ_k FB_k/(k+1)! tt0^(k+1)
    // (fac accumulates 1/2!, 1/3!, ... so FB_j carries the j-th frequency
    // derivative divided by (j+1)!).
    double orbits = st.fb0 * st.tt0;
    double fac = 1.0;
    for (int j = 1; j < kMaxBtxFbIndex; ++j) {
        fac = fac / static_cast<double>(j + 1);
        const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
        if (fbj != nullptr && fbj->is_set) {
            orbits += fac * static_cast<double>(fbj->value) * std::pow(st.tt0, j + 1);
        }
    }

    // Mean anomaly: the fractional part of the orbit count.
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    // Kepler's equation (mean → eccentric anomaly): Newton iteration from
    // the standard phase*(1 + e cos phase) start, tolerance 1e-12.
    double ep =
        st.phase + st.ecc * std::sin(st.phase) * (1.0 + st.ecc * std::cos(st.phase));
    double dep;
    do {
        dep = (st.phase - (ep - st.ecc * std::sin(ep))) / (1.0 - st.ecc * std::cos(ep));
        ep += dep;
    } while (std::fabs(dep) > 1.0e-12);
    st.bige = ep;

    // Blandford–Teukolsky building blocks (Eqs. 20-27 of BT76):
    st.tt = 1.0 - st.ecc * st.ecc;
    st.som = std::sin(st.omega);
    st.com = std::cos(st.omega);
    st.alpha = st.asini * st.som;
    st.beta = st.asini * st.com * std::sqrt(st.tt);
    st.sbe = std::sin(st.bige);
    st.cbe = std::cos(st.bige);
    st.q = st.alpha * (st.cbe - st.ecc) + (st.beta + st.gamma) * st.sbe;
    st.r = -st.alpha * st.sbe + st.beta * st.cbe;
    st.s = 1.0 / (1.0 - st.ecc * st.cbe);
    return st;
}

} // namespace

long_double BTXModel::delay_seconds(const TimingContext& ctx) const
{
    const BtxState st = compute_btx_state(ctx.model, ctx.cache.barycentric_arrival_time);
    // BT torb = −q + 2π·f·q·r·s: here f = FB0 (BTXmodel.C), not 1/PB.
    // NB: the second term uses 2*pi*FB0 (not 2*pi/pb) — BTXmodel.C verbatim.
    const double torb = -st.q + (2.0 * M_PI * st.fb0) * st.q * st.r * st.s;
    return static_cast<long_double>(torb);
}

long_double BTXModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // BTXmodel.C:136-173 partials on the shared prelude. Sign convention:
    // the design matrix wants −d(residual)/dp = the positive derivative of
    // the delay with respect to the parameter (the reference returns the
    // same signs as the delay expressions).
    const BtxState st = compute_btx_state(ctx.model, ctx.cache.barycentric_arrival_time);

    if (canonical_name.rfind("FB", 0) == 0 && canonical_name.size() > 2
        && canonical_name.find_first_not_of("0123456789", 2) == std::string::npos) {
        // FB_k partial (BTXmodel.C:141-154): the orbital phase responds to
        // the k-th frequency coefficient through dθ/dFB_k = tt0^(k+1)/(k+1)!,
        // and the BT torb is linear in the 2π·f·q·r·s term. The reference
        // implements the (k+1)! denominator recursively with tt0 scaled by
        // 1e7 per step (the same 1e7 the column scaling uses):
        //   diff = 2π·r·s·(tt0/1e7);  then diff = (tt0/1e7)/(j+1)·diff, j=1..k.
        const int k = std::stoi(canonical_name.substr(2));
        double tt0_scaled = st.tt0 / 1.0e7;
        double diff = 2.0 * M_PI * st.r * st.s * tt0_scaled;
        for (int j = 1; j <= k; ++j) {
            diff = (1.0 / static_cast<double>(j + 1)) * tt0_scaled * diff;
        }
        return diff;
    }
    // ∂torb/∂A1 (BTXmodel.C "param_a1"): the q term is linear in x = asini
    // through α and β; dq/dx = sin(ω)(cosE − e) + cos(ω)·sinE·√(1−e²).
    if (canonical_name == "A1")
        return st.som * (st.cbe - st.ecc) + st.com * st.sbe * std::sqrt(st.tt);
    // ∂torb/∂ECC (BTXmodel.C "param_ecc"): DD/BT eccentricity partial —
    // −(α(1 + sin²E − e cosE)(1−e²) − β(cosE − e) sinE)·s/(1−e²).
    if (canonical_name == "ECC")
        return -(st.alpha * (1.0 + st.sbe * st.sbe - st.ecc * st.cbe) * st.tt
                 - st.beta * (st.cbe - st.ecc) * st.sbe)
               * st.s / st.tt;
    // ∂torb/∂OM (BTXmodel.C "param_om"): the periastron angle enters through
    // α and β (dα/dω = x cosω, dβ/dω = −x sinω √(1−e²)).
    if (canonical_name == "OM")
        return st.asini
               * (st.com * (st.cbe - st.ecc) - st.som * std::sqrt(st.tt) * st.sbe);
    // ∂torb/∂T0 (BTXmodel.C "param_t0"): shifting T0 changes tt0 by −86400 s,
    // so the partial is −2π·FB0·r·s·86400 (chain rule on the orbit phase).
    if (canonical_name == "T0")
        return -2.0 * M_PI * st.fb0 * st.r * st.s * 86400.0;
    // ∂torb/∂A1DOT (BTXmodel.C "param_a1dot"): x = A1 + A1DOT·tt0, so the
    // A1 partial simply gains a factor tt0.
    if (canonical_name == "A1DOT")
        return (st.som * (st.cbe - st.ecc) + st.com * st.sbe * std::sqrt(st.tt)) * st.tt0;
    // ∂torb/∂OMDOT (BTXmodel.C "param_omdot"): ω gains OMDOT·tt0/year, so the
    // OM partial times tt0 (units: the reference applies no year/SECDAY
    // conversion here — BTXmodel.C verbatim).
    if (canonical_name == "OMDOT")
        return st.asini
               * (st.com * (st.cbe - st.ecc) - st.som * std::sqrt(st.tt) * st.sbe)
               * st.tt0;
    // ∂torb/∂EDOT (BTXmodel.C "param_edot"): e = ECC + EDOT·tt0 (though the
    // delay itself zeroes EDOT), so the ECC partial times tt0.
    if (canonical_name == "EDOT")
        return (-(st.alpha * (1.0 + st.sbe * st.sbe - st.ecc * st.cbe) * st.tt
                  - st.beta * (st.cbe - st.ecc) * st.sbe)
                * st.s / st.tt)
               * st.tt0;
    // ∂torb/∂GAMMA (BTXmodel.C "param_gamma"): γ enters q linearly
    // (q = ... + (β + γ)·sinE), so the delay's −q term gives −sinE; the
    // reference returns +sinE — the design-matrix sign convention (columns
    // are −∂(residual)/∂p) — BTXmodel.C verbatim.
    if (canonical_name == "GAMMA")
        return st.sbe;
    return 0.0L;
}

} // namespace phametron
