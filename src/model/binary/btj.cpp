// BTJ binary orbit model — faithful port of TEMPO2 BTJmodel.C: the BT
// delay with orbital-parameter jumps applied before the orbit evaluation.
//
// Jump semantics (BTJmodel.C verbatim): for each jump index i with BPJEP_i
// set and bbat > BPJEP_i: torb -= BPJPH_i/F0, asini += BPJA1_i, ecc +=
// BPJEC_i, omega += BPJOM_i, pb += BPJPB_i. The jumps accumulate across
// all active indices before the orbit is evaluated. double precision.
//
// The delay and the derivative branch (BTJmodel.C:134-162) share the
// per-TOA prelude through compute_btj_state; the BPJ partials are gated on
// BPJEP being set and bbat > BPJEP.
//
// Reference: Blandford & Teukolsky 1976 with orbital jumps.

#include "phametron/model/binary/btj.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {
// TEMPO2 param_bpjep.aSize = MAX_BPJ_JUMPS = 5.
constexpr int kMaxBtjJumps = 5;

// Per-TOA prelude shared by the delay and the derivative (BTJmodel.C).
// Same Blandford–Teukolsky quantities as BtxState, plus the BTJ-specific
// orbital-jump accumulators: the jumps are folded INTO the state (asini,
// ecc, omega, pb, jump_torb) before the orbit evaluation, exactly as the
// reference mutates local variables before computing the orbit.
struct BtjState {
    double tt0 = 0.0;       // time since T0, seconds
    double pb = 0.0;        // PB in seconds (after any BPJPB_i jumps)
    double ecc = 0.0;       // eccentricity (EDOT zeroed in BTJ)
    double asini = 0.0;     // A1 + A1DOT*tt0 (after BPJA1_i jumps)
    double omega = 0.0;     // periastron angle, rad (after BPJOM_i jumps)
    double gamma = 0.0;     // Einstein delay, s
    double pbdot = 0.0;     // orbital period derivative (XPBDOT zeroed)
    double xpbdot = 0.0;    // XPBDOT — BTJ zeroes it
    double phase = 0.0;     // mean anomaly at the TOA, rad
    double bige = 0.0;      // eccentric anomaly E (Kepler solution), rad
    double tt = 0.0;        // 1 − e²
    double som = 0.0;       // sin(omega)
    double com = 0.0;       // cos(omega)
    double sbe = 0.0;       // sin(E)
    double cbe = 0.0;       // cos(E)
    double alpha = 0.0;     // asini * sin(omega)
    double beta = 0.0;      // asini * cos(omega) * sqrt(1 − e²)
    double jump_torb = 0.0; // accumulated −BPJPH_i/F0 (seconds)
    double q = 0.0;         // BT q term: α(cosE − e) + (β + γ) sinE
    double r = 0.0;         // BT r term: −α sinE + β cosE
    double s = 0.0;         // 1 / (1 − e cosE)
};

BtjState compute_btj_state(const TimingModel& model, const MJD& bbat)
{
    BtjState st;
    // PB and T0 define the orbit; PB must be positive.
    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "BTJ model requires PB > 0 (got {})", pb_ld);
    }

    // Time since T0 (seconds) and orbital period in seconds.
    st.tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);
    st.pb = static_cast<double>(pb_ld * 86400.0L);

    // BTJ zeroes EDOT and XPBDOT (BTJmodel.C) but keeps A1DOT/OMDOT.
    const double edot = 0.0;
    st.ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * st.tt0);
    st.pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    st.xpbdot = 0.0;
    // x = A1 + A1DOT*tt0; ω = (OM + OMDOT*tt0/year_s) → rad (OM in degrees).
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    st.asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * st.tt0);
    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    st.omega = static_cast<double>(
        (model.numeric_or("OM", 0.0L)
         + static_cast<long_double>(omdot * st.tt0 / (86400.0 * 365.25)))
        / (180.0 / M_PI));
    st.gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    // Orbital jumps: accumulate across every active index i (BTJmodel.C).
    // A jump i is active for this TOA when BPJEP_i is set AND bbat > BPJEP_i;
    // the accumulated offsets feed both the orbit evaluation and the BPJ
    // partial derivatives below.
    for (int i = 0; i < kMaxBtjJumps; ++i) {
        const ParameterValue* bpjep =
            model.find_parameter("BPJEP_" + std::to_string(i + 1));
        if (bpjep == nullptr || !bpjep->is_set) {
            continue;
        }
        if (bbat.days > bpjep->value) {
            const ParameterValue* bpjph =
                model.find_parameter("BPJPH_" + std::to_string(i + 1));
            const ParameterValue* bpja1 =
                model.find_parameter("BPJA1_" + std::to_string(i + 1));
            const ParameterValue* bpjec =
                model.find_parameter("BPJEC_" + std::to_string(i + 1));
            const ParameterValue* bpjom =
                model.find_parameter("BPJOM_" + std::to_string(i + 1));
            const ParameterValue* bpjpb =
                model.find_parameter("BPJPB_" + std::to_string(i + 1));
            const long_double f0 = model.numeric_or("F0", 0.0L);
            // BPJPH: a phase jump in seconds → delay shift by −BPJPH/F0.
            if (bpjph != nullptr && bpjph->is_set) {
                st.jump_torb -= static_cast<double>(bpjph->value / f0);
            }
            // The remaining jumps perturb the orbit elements themselves.
            if (bpja1 != nullptr && bpja1->is_set) {
                st.asini += static_cast<double>(bpja1->value);
            }
            if (bpjec != nullptr && bpjec->is_set) {
                st.ecc += static_cast<double>(bpjec->value);
            }
            if (bpjom != nullptr && bpjom->is_set) {
                st.omega += static_cast<double>(bpjom->value); /* Check units */
            }
            if (bpjpb != nullptr && bpjpb->is_set) {
                st.pb += static_cast<double>(bpjpb->value); /* Check units */
            }
        }
    }

    // Mean anomaly from the orbit count: orbits = tt0/PB − ½·PBDOT·(tt0/PB)².
    const double orbits =
        st.tt0 / st.pb - 0.5 * (st.pbdot + st.xpbdot) * std::pow(st.tt0 / st.pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    st.phase = 2.0 * M_PI * (orbits - norbits);

    // Kepler's equation: mean → eccentric anomaly (Newton, tol 1e-12).
    double ep =
        st.phase + st.ecc * std::sin(st.phase) * (1.0 + st.ecc * std::cos(st.phase));
    double dep;
    do {
        dep = (st.phase - (ep - st.ecc * std::sin(ep))) / (1.0 - st.ecc * std::cos(ep));
        ep += dep;
    } while (std::fabs(dep) > 1.0e-12);
    st.bige = ep;

    // Blandford–Teukolsky building blocks (BT76 Eqs. 20-27).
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

long_double BTJModel::delay_seconds(const TimingContext& ctx) const
{
    const BtjState st = compute_btj_state(ctx.model, ctx.cache.barycentric_arrival_time);
    // BT delay −q + (2π/PB)·q·r·s plus the accumulated BPJPH jump delay.
    const double torb = -st.q + (2.0 * M_PI / st.pb) * st.q * st.r * st.s + st.jump_torb;
    return static_cast<long_double>(torb);
}

long_double BTJModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // BTJmodel.C:134-162 partials on the shared prelude. Each branch is
    // the ∂(delay)/∂p for the parameter named canonical_name — the same
    // expressions as the BT model (compare BTModel::delay_derivative_seconds)
    // evaluated on the POST-jump orbit state, plus the BPJ jump partials.
    const BtjState st = compute_btj_state(ctx.model, ctx.cache.barycentric_arrival_time);
    const TimingModel& model = ctx.model;

    // ∂torb/∂PB (BTJmodel.C "param_pb"): orbital period changes the mean
    // motion 2π/PB, hence the −2π·r·s/PB partial scaled by the orbit phase
    // terms — the verbatim expression carries the SECDAY factors.
    if (canonical_name == "PB")
        return -2.0 * M_PI * st.r * st.s / st.pb * 86400.0 * st.tt0 / (86400.0 * st.pb)
               * 86400.0;
    // ∂torb/∂A1: sin(ω)(cosE − e) + cos(ω)·sinE·√(1−e²).
    if (canonical_name == "A1")
        return st.som * (st.cbe - st.ecc) + st.com * st.sbe * std::sqrt(st.tt);
    // ∂torb/∂ECC: −(α(1 + sin²E − e cosE)(1−e²) − β(cosE − e) sinE)·s/(1−e²).
    if (canonical_name == "ECC")
        return -(st.alpha * (1.0 + st.sbe * st.sbe - st.ecc * st.cbe) * st.tt
                 - st.beta * (st.cbe - st.ecc) * st.sbe)
               * st.s / st.tt;
    // ∂torb/∂OM: x(cosω(cosE − e) − sinω·√(1−e²)·sinE).
    if (canonical_name == "OM")
        return st.asini
               * (st.com * (st.cbe - st.ecc) - st.som * std::sqrt(st.tt) * st.sbe);
    // ∂torb/∂T0: T0 shifts tt0 by −86400 s → −2π·r·s·86400/PB.
    if (canonical_name == "T0")
        return -2.0 * M_PI / st.pb * st.r * st.s * 86400.0;
    // ∂torb/∂PBDOT: Q = tt0/PB − ½·PBDOT·(tt0/PB)² → half the PB partial
    // times tt0 (the reference's ½ factor chain).
    if (canonical_name == "PBDOT")
        return 0.5
               * (-2.0 * M_PI * st.r * st.s / st.pb * 86400.0 * st.tt0
                  / (86400.0 * st.pb))
               * st.tt0;
    // ∂torb/∂A1DOT: x = A1 + A1DOT·tt0 → A1 partial · tt0.
    if (canonical_name == "A1DOT")
        return (st.som * (st.cbe - st.ecc) + st.com * st.sbe * std::sqrt(st.tt)) * st.tt0;
    // ∂torb/∂OMDOT: ω gains OMDOT·tt0/year → OM partial · tt0 (no unit
    // conversion, BTJmodel.C verbatim).
    if (canonical_name == "OMDOT")
        return st.asini
               * (st.com * (st.cbe - st.ecc) - st.som * std::sqrt(st.tt) * st.sbe)
               * st.tt0;
    // ∂torb/∂EDOT: e = ECC + EDOT·tt0 (delay zeroes EDOT) → ECC partial · tt0.
    if (canonical_name == "EDOT")
        return (-(st.alpha * (1.0 + st.sbe * st.sbe - st.ecc * st.cbe) * st.tt
                  - st.beta * (st.cbe - st.ecc) * st.sbe)
                * st.s / st.tt)
               * st.tt0;
    // ∂torb/∂GAMMA: γ enters q linearly → ±sinE (the reference's sign
    // convention is the design-matrix one: +sinE).
    if (canonical_name == "GAMMA")
        return st.sbe;

    // BPJ jump partials (BTJmodel.C:146-158): gated on BPJEP_i set and
    // bbat > BPJEP_i. Each derives the delay with respect to the jump
    // element through the same BT building blocks; BPJPH is a time-domain
    // jump (torb −= BPJPH/F0 → ∂/∂BPJPH = 1/F0), BPJA1/BPJEC/BPJOM/BPJPB
    // are evaluated as the A1/ECC/OM/PB partials on the post-jump state.
    for (int i = 0; i < kMaxBtjJumps; ++i) {
        const ParameterValue* bpjep =
            model.find_parameter("BPJEP_" + std::to_string(i + 1));
        if (bpjep == nullptr || !bpjep->is_set
            || !(ctx.cache.barycentric_arrival_time.days > bpjep->value)) {
            continue;
        }
        const std::string suffix = std::to_string(i + 1);
        if (canonical_name == "BPJPH_" + suffix)
            return 1.0 / static_cast<double>(model.numeric_or("F0", 0.0L));
        if (canonical_name == "BPJA1_" + suffix)
            return st.som * (st.cbe - st.ecc) + st.com * std::sqrt(st.tt) * st.sbe;
        if (canonical_name == "BPJEC_" + suffix)
            return -(st.alpha * (1.0 + st.sbe * st.sbe - st.ecc * st.cbe) * st.tt
                     - st.beta * (st.cbe - st.ecc) * st.sbe)
                   * st.s / st.tt;
        if (canonical_name == "BPJOM_" + suffix)
            return st.asini
                   * (st.com * (st.cbe - st.ecc) - st.som * std::sqrt(st.tt) * st.sbe);
        if (canonical_name == "BPJPB_" + suffix)
            return -2.0 * M_PI * st.r * st.s / st.pb * 86400.0 * st.tt0
                   / (86400.0 * st.pb) * 86400.0;
    }
    return 0.0L;
}

} // namespace phametron
