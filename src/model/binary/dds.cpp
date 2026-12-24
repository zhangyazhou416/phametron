// DDS binary orbit model — faithful port of TEMPO2 DDSmodel.C: the DD
// orbit with the SHAPMAX parametrisation of the Shapiro delay
// (sdds = 1 - exp(-shapmax) in place of sin(i); dr/dth zeroed). The delay
// path is the shared DD core with the sdds substitution — identical
// statement order to DDSmodel.C.
//
// Reference: Damour & Deruelle 1986 with the Shapiro parametrisation used
// for near-edge-on systems (e.g. Kramer et al. 2006, Science 314, 97).

#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/binary/dds.hpp"
#include "phametron/model/timing_model.hpp"

#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDSModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    // DDSmodel.C: si is NOT read from SINI; sdds = 1 - exp(-shapmax) takes
    // its place in the brace term.
    const long_double shapmax = model.numeric_or("SHAPMAX", 0.0L);
    const long_double sdds = 1.0 - std::exp(-1.0 * shapmax);
    // DDSmodel.C: m2 = am2*SUNMASS, same scaling as DD.
    const long_double sunmass = 4.925490947e-6;
    const long_double m2 = model.numeric_or("M2", 0.0L) * sunmass;
    return dd_delay_core(model, ctx.cache.barycentric_arrival_time, sdds, m2, 0.0L, 0.0L);
}

long_double DDSModel::delay_derivative_seconds(const TimingContext& ctx,
                                               const std::string& canonical_name) const
{
    // DDSmodel.C's param >= 0 branch = DD's with si -> sdds everywhere.
    const TimingModel& model = ctx.model;
    const long_double shapmax = model.numeric_or("SHAPMAX", 0.0L);
    const long_double sdds = 1.0 - std::exp(-1.0 * shapmax);
    const long_double sunmass = 4.925490947e-6;
    const long_double m2 = model.numeric_or("M2", 0.0L) * sunmass;

    DDFamilyQuantities q;
    (void)dd_delay_core(model,
                        ctx.cache.barycentric_arrival_time,
                        sdds,
                        m2,
                        0.0L,
                        0.0L,
                        &q);

    const long_double csigma = q.x * (-q.sw * q.su + q.sqr1me2 * q.cw * q.cu) / q.onemecu;
    const long_double ce =
        q.su * csigma - q.x * q.sw - q.ecc * q.x * q.cw * q.su / q.sqr1me2;
    const long_double cx = q.sw * q.cume + q.sqr1me2 * q.cw * q.su;
    const long_double comega = q.x * (q.cw * q.cume - q.sqr1me2 * q.sw * q.su);
    const long_double cm2 = -2 * q.dlogbr;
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
    if (canonical_name == "OMDOT")
        return q.ae * comega / (an * 360.0 / (2.0 * M_PI) * 365.25 * 86400.0L);
    if (canonical_name == "T0")
        return -csigma * an * 86400.0L;
    if (canonical_name == "PBDOT")
        return 0.5 * tt0 * (-csigma * an * 86400.0L * tt0 / (pb * 86400.0L));
    if (canonical_name == "GAMMA")
        return q.su;
    if (canonical_name == "M2")
        return cm2 * sunmass;
    if (canonical_name == "A1DOT")
        return cx * tt0;
    return 0.0L;
}

} // namespace phametron
