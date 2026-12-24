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

long_double ELL1kModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    const double a0 = 0.0;
    const double b0 = 0.0;

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "ELL1k model requires PB > 0 (got {})", pb_ld);
    }
    const double pb = static_cast<double>(pb_ld * 86400.0L);

    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    // OMDOT in rad/s (ELL1kmodel.C converts with pi/(180*SECDAY*365.25)).
    double omdot = 0.0;
    const ParameterValue* omdot_param = model.find_parameter("OMDOT");
    if (omdot_param != nullptr && omdot_param->is_set) {
        omdot =
            static_cast<double>(omdot_param->value * M_PI / (180.0 * 86400.0 * 365.25));
    }

    const double nb = 2.0 * M_PI / pb;
    const double an = 2.0 * M_PI / pb - omdot;

    double si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    if (si > 1.0) {
        PHAMETRON_LOG_WARN("model.binary", "ELL1k: SINI > 1.0, setting to 1");
        si = 1.0;
    }

    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    const double m2 = am2 * kEll1kSolarMassTime;
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));

    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0asc) * 86400.0;
    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    const double x = x0 + xdot * tt0;

    // Secular rotation of the Laplace-Lagrange parameters (EPS1DOT/EPS2DOT
    // are overridden — ELL1kmodel.C verbatim).
    const double e1 = eps1 * std::cos(omdot * tt0) + eps2 * std::sin(omdot * tt0);
    const double e2 = eps2 * std::cos(omdot * tt0) - eps1 * std::sin(omdot * tt0);

    const double dre =
        x
        * (std::sin(phase)
           - 0.5 * (e1 * (std::cos(2.0 * phase) + 3.0) - e2 * std::sin(2.0 * phase)));
    const double drep = x * std::cos(phase);
    const double drepp = -x * std::sin(phase);

    const double brace = 1.0 - si * std::sin(phase);
    const double dlogbr = std::log(brace);
    const double ds = -2.0 * m2 * dlogbr;
    const double da = a0 * std::sin(phase) + b0 * std::cos(phase);

    const double d2bar = dre
                             * (1.0 - an * drep + std::pow(an * drep, 2)
                                + 0.5 * std::pow(an, 2) * dre * drepp)
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

} // namespace phametron
