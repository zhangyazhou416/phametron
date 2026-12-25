// DDH binary orbit model — faithful port of TEMPO2 DDHmodel.C: the DD
// orbit with the FW10 harmonic Shapiro parametrisation. The delay path is
// byte-for-byte the DD core (DDHmodel.C is a copy of DDmodel.C with dr/dth
// zeroed and si/m2 derived from H3/STIG); the shared core makes that
// identity structural rather than incidental.
//
// Requires both H3 and STIG (DDHmodel.C exits otherwise).
// Reference: Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/binary/ddh.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDHModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const ParameterValue* h3 = model.find_parameter("H3");
    const ParameterValue* stig = model.find_parameter("STIG");
    if (h3 == nullptr || !h3->is_set || stig == nullptr || !stig->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "the DDH model requires both H3 and STIG in the .par file");
    }

    // FW10 Eq. 22 and Eq. 20 (DDHmodel.C verbatim). NB: m2 = h3/stig^3 is
    // ALREADY in TSUN units — DDHmodel.C uses it directly without the
    // am2*SUNMASS scaling the plain DD model applies.
    const long_double stig_val = stig->value;
    const long_double si = 2.0 * stig_val / (1.0 + std::pow(stig_val, 2.0));
    const long_double m2 = h3->value / std::pow(stig_val, 3.0); // Shapiro r

    // dr/dth zeroed in DDHmodel.C ("WHAT SHOULD THESE BE SET TO?").
    return dd_delay_core(model, ctx.cache.barycentric_arrival_time, si, m2, 0.0L, 0.0L);
}

long_double DDHModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // DDHmodel.C:192-248 — the DD Eq. 62a-62k partials on the FW10 inputs,
    // plus the H3/STIG partials through lgf (the FW10 Shapiro factor).
    // The per-TOA intermediates come from the shared DD core: dd_delay_core
    // is called with the FW10 (si, m2) and fills DDFamilyQuantities (x,
    // ecc, su/cu, sw/cw, brace, dlogbr, ae, omega, ...).
    const TimingModel& model = ctx.model;
    const ParameterValue* h3 = model.find_parameter("H3");
    const ParameterValue* stig = model.find_parameter("STIG");
    if (h3 == nullptr || !h3->is_set || stig == nullptr || !stig->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "the DDH model requires both H3 and STIG in the .par file");
    }
    // FW10 Eq. 22 / Eq. 20: sin i and companion mass (TSUN units) from the
    // harmonic parameters H3 (the Shapiro r) and STIG (sin i).
    const long_double stig_val = stig->value;
    const long_double si = 2.0 * stig_val / (1.0 + std::pow(stig_val, 2.0));
    const long_double m2 = h3->value / std::pow(stig_val, 3.0);

    DDFamilyQuantities q;
    (void)
        dd_delay_core(model, ctx.cache.barycentric_arrival_time, si, m2, 0.0L, 0.0L, &q);

    // DD Eq. 62a-62k building blocks (same names as the DD/DDGR/DDK partials):
    //   csigma (∂dre/∂phase), ce (∂/∂e), cx (∂/∂x), comega (∂/∂ω),
    //   cgamma = sin u (∂/∂GAMMA), cm2 = −2 log(brace) (∂/∂m2),
    //   csi (∂/∂sin i).
    const long_double csigma = q.x * (-q.sw * q.su + q.sqr1me2 * q.cw * q.cu) / q.onemecu;
    const long_double ce =
        q.su * csigma - q.x * q.sw - q.ecc * q.x * q.cw * q.su / q.sqr1me2;
    const long_double cx = q.sw * q.cume + q.sqr1me2 * q.cw * q.su;
    const long_double comega = q.x * (q.cw * q.cume - q.sqr1me2 * q.sw * q.su);
    const long_double cgamma = q.su;
    const long_double cm2 = -2 * q.dlogbr;
    const long_double csi =
        2 * q.m2_tsun * (q.sw * q.cume + q.sqr1me2 * q.cw * q.su) / q.brace;

    // FW10 Shapiro log factor: lgf = log[(1 + e cos ae) / (1 + ζ² − 2ζ sin(ae+ω))]
    // — the H3/STIG partials go through this derivative of the harmonic sum.
    const long_double lgf = std::log(
        (1.0 + q.ecc * std::cos(q.ae))
        / (1.0 + std::pow(stig_val, 2.0) - 2.0 * stig_val * std::sin(q.ae + q.omega)));

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    const long_double pb = pb_ld * 86400.0L;
    const long_double an = 2.0 * M_PI / pb;
    const long_double tt0 =
        (ctx.cache.barycentric_arrival_time.days - model.numeric_or("T0", 0.0L))
        * 86400.0L;

    // ∂/∂PB: mean motion 2π/PB → phase partial scaled by an·tt0/PB.
    if (canonical_name == "PB")
        return -csigma * an * 86400.0L * tt0 / (pb * 86400.0L);
    // ∂/∂A1, ∂/∂ECC, ∂/∂OM: the core DD partials.
    if (canonical_name == "A1")
        return cx;
    if (canonical_name == "ECC")
        return ce;
    if (canonical_name == "OM")
        return comega;
    // ∂/∂OMDOT: the periastron advance per orbit enters through ae, divided
    // by an·(360·rad·365.25·SECDAY) (the DD OMDOT conversion).
    if (canonical_name == "OMDOT")
        return q.ae * comega / (an * 360.0 / (2.0 * M_PI) * 365.25 * 86400.0L);
    // ∂/∂T0: shifting T0 moves tt0 by −86400 s → csigma·an·SECDAY.
    if (canonical_name == "T0")
        return -csigma * an * 86400.0L;
    // ∂/∂PBDOT: the quadratic orbit-count term → half the PB partial · tt0.
    if (canonical_name == "PBDOT")
        return 0.5 * tt0 * (-csigma * an * 86400.0L * tt0 / (pb * 86400.0L));
    // ∂/∂SINI, ∂/∂GAMMA, ∂/∂M2: Shapiro/aberration partials (M2 carries the
    // SUNMASS scaling).
    if (canonical_name == "SINI")
        return csi;
    if (canonical_name == "GAMMA")
        return cgamma;
    if (canonical_name == "M2")
        return cm2 * 4.925490947e-6L;
    // ∂/∂A1DOT: x = A1 + A1DOT·tt0 → cx·tt0.
    if (canonical_name == "A1DOT")
        return cx * tt0;
    // ∂/∂H3: the FW10 harmonic partial — m2 = H3/STIG³ and lgf depends on
    // the orbit, so ∂(Shapiro)/∂H3 = 2/STIG³·lgf.
    if (canonical_name == "H3")
        return 2.0 / std::pow(stig_val, 3.0) * lgf;
    // ∂/∂STIG: −2·m2/STIG·[1 + 3·lgf − (1 − STIG²)/(1 + STIG² − 2·STIG·sin(ae+ω))].
    if (canonical_name == "STIG")
        return -2.0 * m2 / stig_val
               * (1.0 + 3.0 * lgf
                  - (1.0 - stig_val * stig_val)
                        / (1.0 + stig_val * stig_val
                           - 2.0 * stig_val * std::sin(q.ae + q.omega)));
    return 0.0L;
}

} // namespace phametron
