// DD binary orbit model — faithful port of TEMPO2 DDmodel.C.
//
// Precision note: DDmodel.C declares every intermediate as `longdouble`, so
// the port keeps long double arithmetic throughout (unlike BT/ELL1, which
// run in double). The constants are spelled as in the original so the
// rounding matches.
//
// Reference: Damour & Deruelle 1986, Ann. Inst. H. Poincare 44, 263
// (equations cited inline as "DD Eq.").

#include "phametron/model/binary/dd.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDModel::delay_seconds(const TimingModel& model, MJD bbat) const {
    const long_double rad2deg = 180.0 / M_PI;
    const long_double sunmass = 4.925490947e-6;

    long_double dr  = model.numeric_or("DR", 0.0L);
    long_double dth = model.numeric_or("DTH", 0.0L);
    long_double si  = model.numeric_or("SINI", 0.0L);
    if (si > 1.0L) {
        // TEMPO2: "SIN I > 1.0, setting to 1: should probably use DDS model".
        PHAMETRON_LOG_WARN("model.binary", "DD: SINI > 1.0, setting to 1");
        si = 1.0L;
    }

    const long_double am2 = model.numeric_or("M2", 0.0L);
    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "DD model requires PB > 0 (got {})", pb_ld);
    }
    const long_double pb = pb_ld * 86400.0L;
    const long_double an = 2.0 * M_PI / pb;
    // OMDOT is in deg/yr; k is the periastron advance rate in rad per orbit.
    const long_double k  = model.numeric_or("OMDOT", 0.0L) / (rad2deg * 365.25 * 86400.0 * an);
    const long_double m2 = am2 * sunmass;

    const long_double t0 = model.numeric_or("T0", 0.0L);
    const long_double ct = bbat.days;
    const long_double tt0 = (ct - t0) * 86400.0L;

    const long_double gamma = model.numeric_or("GAMMA", 0.0L);
    const long_double a0 = 0.0L;
    const long_double b0 = 0.0L;
    const long_double omz = model.numeric_or("OM", 0.0L);

    const long_double xdot   = model.numeric_or("A1DOT", 0.0L);
    const long_double pbdot  = model.numeric_or("PBDOT", 0.0L);
    const long_double edot   = model.numeric_or("EDOT", 0.0L);
    const long_double xpbdot = model.numeric_or("XPBDOT", 0.0L);

    const long_double x   = model.numeric_or("A1", 0.0L) + xdot * tt0;
    const long_double ecc = model.numeric_or("ECC", 0.0L) + edot * tt0;
    const long_double er  = ecc * (1.0 + dr);
    const long_double eth = ecc * (1.0 + dth);

    if (ecc < 0.0 || ecc > 1.0) {
        PHAMETRON_THROW(ParFileError,
                        "DDmodel: problem with eccentricity = {}",
                        model.numeric_or("ECC", 0.0L));
    }

    const long_double orbits = tt0 / pb - 0.5L * (pbdot + xpbdot) * (tt0 / pb) * (tt0 / pb);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const long_double phase = 2.0 * M_PI * (orbits - norbits);

    // Eccentric anomaly u by iterating Kepler's equation.
    long_double u = phase + ecc * std::sin(phase) * (1.0 + ecc * std::cos(phase));
    long_double du;
    do {
        du = (phase - (u - ecc * std::sin(u))) / (1.0 - ecc * std::cos(u));
        u = u + du;
    } while (std::fabs(du) > 1.0e-12);

    // DD equations 17b, 17c, 29, 46-52.
    const long_double su = std::sin(u);
    const long_double cu = std::cos(u);
    const long_double onemecu = 1.0 - ecc * cu;
    const long_double cae = (cu - ecc) / onemecu;
    const long_double sae = std::sqrt(1.0 - std::pow(ecc, 2)) * su / onemecu;
    long_double ae = std::atan2(sae, cae);
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    ae = 2.0 * M_PI * orbits + ae - phase;
    const long_double omega = omz / rad2deg + k * ae;
    const long_double sw = std::sin(omega);
    const long_double cw = std::cos(omega);
    const long_double alpha = x * sw;
    const long_double beta  = x * std::sqrt(1 - std::pow(eth, 2)) * cw;
    const long_double bg    = beta + gamma;
    const long_double dre   = alpha * (cu - er) + bg * su;
    const long_double drep  = -alpha * su + bg * cu;
    const long_double drepp = -alpha * cu - bg * su;
    const long_double anhat = an / onemecu;

    // DD equations 26, 27, 57.
    const long_double sqr1me2 = std::sqrt(1 - std::pow(ecc, 2));
    const long_double cume    = cu - ecc;
    const long_double brace   = onemecu - si * (sw * cume + sqr1me2 * cw * su);
    const long_double dlogbr  = std::log(brace);
    const long_double ds      = -2 * m2 * dlogbr;
    const long_double da      = a0 * (std::sin(omega + ae) + ecc * sw) +
                                b0 * (std::cos(omega + ae) + ecc * cw);

    // DD equation 42: the orbital time correction.
    const long_double d2bar =
        dre * (1.0 - anhat * drep +
               std::pow(anhat, 2) * (std::pow(drep, 2) + 0.5 * dre * drepp -
                                     0.5 * ecc * su * dre * drep / onemecu)) +
        ds + da;
    const long_double torb = -d2bar;
    return torb;
}

} // namespace phametron
