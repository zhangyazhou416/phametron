// BTX binary orbit model — faithful port of TEMPO2 BTXmodel.C: the BT
// delay with the orbital frequency expanded as the FB0..FB19 polynomial.
// NB: PB/PBDOT/A1DOT/OMDOT are unused by BTX (the original comments them
// out); EDOT is zeroed. The delay's second term uses 2*pi*FB0 (not 2*pi/pb).
// double precision.
//
// Reference: Blandford & Teukolsky 1976 with the FB polynomial extension.

#include "phametron/model/binary/btx.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {
constexpr int kMaxBtxFbIndex = 20; // TEMPO2 param_fb.aSize = 20
} // namespace

long_double BTXModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    const ParameterValue* fb0 = model.find_parameter("FB0");
    if (fb0 == nullptr || !fb0->is_set) {
        PHAMETRON_THROW(ParFileError, "BTX model requires FB0 (orbital frequency)");
    }
    const double fb0_val = static_cast<double>(fb0->value);

    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    double tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);

    const double edot = 0.0;
    double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * tt0);
    if (ecc < 0.0 || ecc > 1.0) {
        PHAMETRON_THROW(ParFileError,
                        "BTXmodel: problem with eccentricity = {}",
                        model.numeric_or("ECC", 0.0L));
    }

    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    double asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * tt0);
    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    const double omega =
        static_cast<double>((model.numeric_or("OM", 0.0L)
                             + static_cast<long_double>(omdot * tt0 / (86400.0 * 365.25)))
                            / (180.0 / M_PI));
    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    double torb = 0.0;

    // Orbital frequency polynomial: orbits = FB0*tt0 + Σ_k FB_k/(k+1)! tt0^(k+1)
    double orbits = fb0_val * tt0;
    double fac = 1.0;
    for (int j = 1; j < kMaxBtxFbIndex; ++j) {
        fac = fac / static_cast<double>(j + 1);
        const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
        if (fbj != nullptr && fbj->is_set) {
            orbits += fac * static_cast<double>(fbj->value) * std::pow(tt0, j + 1);
        }
    }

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
    // NB: the second term uses 2*pi*FB0 (not 2*pi/pb) — BTXmodel.C verbatim.
    torb = -q + (2.0 * M_PI * fb0_val) * q * r * s + torb;
    return static_cast<long_double>(torb);
}

} // namespace phametron
