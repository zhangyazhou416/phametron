// BT binary orbit model — faithful port of TEMPO2 BTmodel.C.
//
// Precision note: BTmodel.C declares all of its variables as `double`
// (while formResiduals.C works in long double). Every intermediate below is
// therefore computed in double and rounded to double at exactly the places
// the original assigns to a double variable — this keeps torb bit-identical
// to TEMPO2.
//
// Reference: Blandford & Teukolsky 1976, ApJ 205, 580.

#include "phametron/model/binary/bt.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double BTModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;
    // TEMPO2 BTmodel.C: tt0 = (bbat - T0) * SECDAY (long double expression
    // narrowed to the double variable tt0).
    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "BT model requires PB > 0 (got {})", pb_ld);
    }

    const double tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);
    const double pb = static_cast<double>(pb_ld * 86400.0L);

    // BTmodel.C hardcodes edot = 0.0 and xpbdot = 0.0.
    const double edot = 0.0;
    const double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * tt0);
    if (ecc < 0.0 || ecc > 1.0) {
        PHAMETRON_THROW(ParFileError,
                        "BTmodel: problem with eccentricity = {}",
                        static_cast<double>(model.numeric_or("ECC", 0.0L)));
    }

    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double xpbdot = 0.0;
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * tt0);

    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    // omega = (OM + OMDOT * tt0 / (SECDAY * 365.25)) / (180/pi), degrees -> rad.
    const double omega =
        static_cast<double>((model.numeric_or("OM", 0.0L)
                             + static_cast<long_double>(omdot * tt0 / (86400.0 * 365.25)))
                            / (180.0 / M_PI));
    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    // Orbital phase: PBDOT + XPBDOT (XPBDOT is zero in the BT model).
    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    // Kepler's equation by fixed-point iteration (TEMPO2's Pat Wallace port).
    double ep = phase + ecc * std::sin(phase) * (1.0 + ecc * std::cos(phase));
    double dep;
    do {
        dep = (phase - (ep - ecc * std::sin(ep))) / (1.0 - ecc * std::cos(ep));
        ep += dep;
    } while (std::fabs(dep) > 1.0e-12);
    const double bige = ep;

    const double tt = 1.0 - ecc * ecc;
    const double som = std::sin(omega);
    const double com = std::cos(omega);

    const double alpha = asini * som;
    const double beta = asini * com * std::sqrt(tt);
    const double sbe = std::sin(bige);
    const double cbe = std::cos(bige);
    const double q = alpha * (cbe - ecc) + (beta + gamma) * sbe;
    const double r = -alpha * sbe + beta * cbe;
    const double s = 1.0 / (1.0 - ecc * cbe);

    const double torb = -q + (2.0 * M_PI / pb) * q * r * s;
    return static_cast<long_double>(torb);
}

long_double BTModel::delay_derivative_seconds(const TimingContext& ctx,
                                              const std::string& canonical_name) const
{
    // TEMPO2 BTmodel.C param >= 0 branch, verbatim (all quantities re-derived
    // exactly as the delay path derives them).
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    const double tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);
    const double pb = static_cast<double>(pb_ld * 86400.0L);

    const double edot = 0.0;
    const double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * tt0);
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double xpbdot = 0.0;
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * tt0);
    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    const double omega =
        static_cast<double>((model.numeric_or("OM", 0.0L)
                             + static_cast<long_double>(omdot * tt0 / (86400.0 * 365.25)))
                            / (180.0 / M_PI));
    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    double ep = phase + ecc * std::sin(phase) * (1.0 + ecc * std::cos(phase));
    double dep;
    do {
        dep = (phase - (ep - ecc * std::sin(ep))) / (1.0 - ecc * std::cos(ep));
        ep += dep;
    } while (std::fabs(dep) > 1.0e-12);
    const double bige = ep;

    const double tt = 1.0 - ecc * ecc;
    const double som = std::sin(omega);
    const double com = std::cos(omega);
    const double alpha = asini * som;
    const double beta = asini * com * std::sqrt(tt);
    const double sbe = std::sin(bige);
    const double cbe = std::cos(bige);
    const double q = alpha * (cbe - ecc) + (beta + gamma) * sbe;
    const double r = -alpha * sbe + beta * cbe;
    const double s = 1.0 / (1.0 - ecc * cbe);

    if (canonical_name == "PB")
        return -2.0 * M_PI * r * s / pb * 86400.0 * tt0 / (86400.0 * pb) * 86400.0;
    if (canonical_name == "A1")
        return som * (cbe - ecc) + com * sbe * std::sqrt(tt);
    if (canonical_name == "ECC")
        return -(alpha * (1.0 + sbe * sbe - ecc * cbe) * tt - beta * (cbe - ecc) * sbe)
               * s / tt;
    if (canonical_name == "OM")
        return asini * (com * (cbe - ecc) - som * std::sqrt(tt) * sbe);
    if (canonical_name == "T0")
        return -2.0 * M_PI / pb * r * s * 86400.0;
    if (canonical_name == "PBDOT")
        return 0.5 * (-2.0 * M_PI * r * s / pb * 86400.0 * tt0 / (86400.0 * pb)) * tt0;
    if (canonical_name == "A1DOT")
        return (som * (cbe - ecc) + com * sbe * std::sqrt(tt)) * tt0;
    if (canonical_name == "OMDOT")
        return asini * (com * (cbe - ecc) - som * std::sqrt(tt) * sbe) * tt0;
    if (canonical_name == "EDOT")
        return (-(alpha * (1.0 + sbe * sbe - ecc * cbe) * tt - beta * (cbe - ecc) * sbe)
                * s / tt)
               * tt0;
    if (canonical_name == "GAMMA")
        return sbe;
    return 0.0L;
}

} // namespace phametron
