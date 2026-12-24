// MSS binary orbit model — faithful port of TEMPO2 MSSmodel.C: the DD orbit
// with the Wex-style secular evolution of x/omega (via ae, the eccentric
// term, rather than tt0), plus the SHAPMAX Shapiro parametrisation and the
// orbital-parallax term (ORBPX). double precision, expression order
// verbatim.
//
// Notable conventions replicated:
//   - e2dot/ORBPX carry built-in 1e-20/1/3.086e21 scalings at read time;
//   - xi/xii/oii scaled from A1DOT/A2DOT/OM2DOT by 1e-20/an^2;
//   - x and omega evolve with ae (not tt0): x = x0 + xi*ae + xii*ae^2/2;
//   - Kepler iteration tolerance 1e-14 (1e-12 in plain DD);
//   - shapparam = -log(brace') added as -SHAPMAX*shapparam on top of d2bar;
//   - the orbital parallax term cpx subtracted when ORBPX set.
//
// Reference: Wex 1998 (formalism); MSS as implemented in TEMPO2
// (MSSmodel.C — "MSS" = modified DD with secular terms).

#include "phametron/model/binary/mss.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double MSSModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    constexpr double rad = 180.0 / M_PI;
    constexpr double sunmass = 4.925490947e-6;

    double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double x2dot = static_cast<double>(model.numeric_or("A2DOT", 0.0L));
    const double e2dot = static_cast<double>(model.numeric_or("E2DOT", 0.0L)) * 1e-20;
    const double orbpx = static_cast<double>(model.numeric_or("ORBPX", 0.0L)) / 3.086e21;
    const double dth = static_cast<double>(model.numeric_or("DTH", 0.0L));
    double si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    const double a0 = static_cast<double>(model.numeric_or("A0", 0.0L));
    const double b0 = static_cast<double>(model.numeric_or("B0", 0.0L));
    const double dr = static_cast<double>(model.numeric_or("DR", 0.0L));
    const double omdot_in = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));
    const double om2dot = static_cast<double>(model.numeric_or("OM2DOT", 0.0L));
    const double edot = static_cast<double>(model.numeric_or("EDOT", 0.0L));
    const double shapmax = static_cast<double>(model.numeric_or("SHAPMAX", 0.0L));

    const long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "MSS model requires PB > 0 (got {})", pb_ld);
    }
    const double pb = static_cast<double>(pb_ld * 86400.0L);
    const double eccentricity = static_cast<double>(model.numeric_or("ECC", 0.0L));
    const double a1 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double omega_deg = static_cast<double>(model.numeric_or("OM", 0.0L));

    const double an = 2.0 * M_PI / pb;
    const double ecc0 = eccentricity;
    const double x0 = a1;
    const double omega0 = omega_deg / rad;
    const double kk = omdot_in / an / (rad * 365.25 * 86400.0);
    const double xi = xdot / an;
    const double m2 = am2 * sunmass;

    const double tt0 =
        static_cast<double>((bbat.days - model.numeric_or("T0", 0.0L)) * 86400.0L);
    const double orbits = tt0 / pb - 0.5 * pbdot * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);
    const double ecc = ecc0 + edot * tt0 + 0.5 * e2dot * tt0 * tt0;
    const double er = ecc * (1.0 + dr);
    const double eth = ecc * (1.0 + dth);

    // Kepler iteration (1e-14 tolerance in MSSmodel.C).
    double u = phase + ecc * std::sin(phase) * (1 + ecc * std::cos(phase));
    double du;
    do {
        du = (phase - (u - ecc * std::sin(u))) / (1.0 - ecc * std::cos(u));
        u = u + du;
    } while (std::fabs(du) > 1.0e-14);

    const double su = std::sin(u);
    const double cu = std::cos(u);
    const double onemecu = 1.0 - ecc * cu;
    const double cae = (cu - ecc) / onemecu;
    const double sae = std::sqrt(1.0 - std::pow(ecc, 2)) * su / onemecu;
    double ae = std::atan2(sae, cae);
    if (ae < 0.0) {
        ae = ae + 2.0 * M_PI;
    }
    ae = 2.0 * M_PI * orbits + ae - phase;

    const double xii = 1e-20 * x2dot / an / an;
    const double oii = 1e-20 * om2dot / an / an;

    const double x = x0 + xi * ae + 0.5 * xii * std::pow(ae, 2);
    const double omega = omega0 + kk * ae + 0.5 * oii * std::pow(ae, 2.0);

    const double sw = std::sin(omega);
    const double cw = std::cos(omega);
    const double alpha = x * sw;
    const double beta = x * std::sqrt(1 - std::pow(eth, 2)) * cw;
    const double bg = beta + gamma;
    const double dre = alpha * (cu - er) + bg * su;
    const double drep = -alpha * su + bg * cu;
    const double drepp = -alpha * cu - bg * su;
    const double anhat = an / onemecu;

    const double sqr1me2 = std::sqrt(1 - std::pow(ecc, 2));
    const double cume = cu - ecc;
    const double brace = onemecu - si * (sw * cume + sqr1me2 * cw * su);
    const double dlogbr = std::log(brace);
    const double ds = -2.0 * m2 * dlogbr;
    const double da =
        a0 * (std::sin(omega + ae) + ecc * sw) + b0 * (std::cos(omega + ae) + ecc * cw);

    const double d2bar = dre
                             * (1 - anhat * drep
                                + (std::pow(anhat, 2))
                                      * (std::pow(drep, 2) + 0.5 * dre * drepp
                                         - 0.5 * ecc * su * dre * drep / onemecu))
                         + ds + da;
    double torb = -d2bar;

    // SHAPMAX parametrisation (MSSmodel.C): shapparam = -log(brace'), added
    // as -SHAPMAX*shapparam on top of the standard d2bar.
    const double shapparam = -std::log(
        1 - ecc * cu
        - (std::sin(omega) * (cu - ecc) + std::sqrt(1 - ecc * ecc) * std::cos(omega) * su)
              * si);
    torb -= shapmax * shapparam;

    // Orbital parallax term (MSSmodel.C): subtracted when ORBPX is set.
    const double so = std::sin(omega);
    const double co = std::cos(omega);
    const double cpx =
        1e2 * 299792458.0 * x * x / 2.0
        * (1.0 / si / si - 0.5 + 0.5 * ecc * ecc * (1 + so * so - 3 / si / si)
           - 2 * ecc * (1.0 / si / si - so * so) * (cu - ecc)
           + std::sqrt(1 - ecc * ecc) * std::sin(2 * omega)
                 * (ecc * su - 0.5 * std::sin(2 * u))
           + 0.5 * (std::cos(2 * omega) + ecc * ecc * (1.0 / si / si + co * co))
                 * std::cos(2 * u));
    if (orbpx != 0) {
        torb -= cpx * orbpx;
    }

    return static_cast<long_double>(torb);
}

} // namespace phametron
