// DD derivative branch — port of TEMPO2 DDmodel.C's param >= 0 section
// (DD Eq. 62a-62k partials). Long double precision, like the original.
// Shares the numerical path with the delay through dd_delay_core.

#include "phametron/model/binary/dd.hpp"
#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/timing_model.hpp"

#include <cmath>

namespace phametron {

long_double DDModel::delay_derivative_seconds(const TimingContext& ctx,
                                              const std::string& canonical_name) const
{
    const TimingModel& model = ctx.model;

    // The DD partials reuse the exact intermediates of the delay evaluation.
    DDFamilyQuantities q;
    (void)dd_delay_core(model,
                        ctx.cache.barycentric_arrival_time,
                        model.numeric_or("SINI", 0.0L),
                        model.numeric_or("M2", 0.0L) * 4.925490947e-6L,
                        model.numeric_or("DR", 0.0L),
                        model.numeric_or("DTH", 0.0L),
                        &q);

    // DD Eq. 62a-62k partial derivatives, verbatim from DDmodel.C.
    const long_double csigma = q.x * (-q.sw * q.su + q.sqr1me2 * q.cw * q.cu) / q.onemecu;
    const long_double ce =
        q.su * csigma - q.x * q.sw - q.ecc * q.x * q.cw * q.su / q.sqr1me2;
    const long_double cx = q.sw * q.cume + q.sqr1me2 * q.cw * q.su;
    const long_double comega = q.x * (q.cw * q.cume - q.sqr1me2 * q.sw * q.su);
    const long_double cgamma = q.su;
    const long_double cm2 = -2 * q.dlogbr;
    const long_double csi =
        2 * q.m2_tsun * (q.sw * q.cume + q.sqr1me2 * q.cw * q.su) / q.brace;

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    const long_double pb = pb_ld * 86400.0L;
    const long_double an = 2.0 * M_PI / pb;
    const long_double tt0 =
        (ctx.cache.barycentric_arrival_time.days - model.numeric_or("T0", 0.0L))
        * 86400.0L;

    if (canonical_name == "PB")
        return -csigma * an * 86400.0L * tt0 / (pb * 86400.0L);
    if (canonical_name == "A1")
        return cx;
    if (canonical_name == "ECC")
        return ce;
    if (canonical_name == "EDOT")
        return ce * tt0;
    if (canonical_name == "OM")
        return comega;
    // OMDOT derivative: ae*comega/(an * 360 rad * 365.25 days * 86400 s/day)
    // — converts the per-orbit k back to per-year degrees.
    if (canonical_name == "OMDOT")
        return q.ae * comega / (an * 360.0 / (2.0 * M_PI) * 365.25 * 86400.0L);
    if (canonical_name == "T0")
        return -csigma * an * 86400.0L;
    if (canonical_name == "PBDOT")
        return 0.5 * tt0 * (-csigma * an * 86400.0L * tt0 / (pb * 86400.0L));
    if (canonical_name == "SINI")
        return csi;
    if (canonical_name == "GAMMA")
        return cgamma;
    if (canonical_name == "M2")
        return cm2 * 4.925490947e-6L;
    if (canonical_name == "A1DOT") // also known as xdot
        return cx * tt0;
    return 0.0L;
}

} // namespace phametron
