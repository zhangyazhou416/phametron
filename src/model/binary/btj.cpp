// BTJ binary orbit model — faithful port of TEMPO2 BTJmodel.C: the BT
// delay with orbital-parameter jumps applied before the orbit evaluation.
//
// Jump semantics (BTJmodel.C verbatim): for each jump index i with BPJEP_i
// set and bbat > BPJEP_i: torb -= BPJPH_i/F0, asini += BPJA1_i, ecc +=
// BPJEC_i, omega += BPJOM_i, pb += BPJPB_i. The jumps accumulate across
// all active indices before the orbit is evaluated. double precision.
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
} // namespace

long_double BTJModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    const long_double t0_ld = model.numeric_or("T0", 0.0L);
    long_double pb_ld = model.numeric_or("PB", 0.0L);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "BTJ model requires PB > 0 (got {})", pb_ld);
    }

    double tt0 = static_cast<double>((bbat.days - t0_ld) * 86400.0L);
    double pb = static_cast<double>(pb_ld * 86400.0L);

    const double edot = 0.0;
    double ecc = static_cast<double>(model.numeric_or("ECC", 0.0L) + edot * tt0);
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double xpbdot = 0.0;
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    double asini = static_cast<double>(model.numeric_or("A1", 0.0L) + xdot * tt0);
    const double omdot = static_cast<double>(model.numeric_or("OMDOT", 0.0L));
    double omega =
        static_cast<double>((model.numeric_or("OM", 0.0L)
                             + static_cast<long_double>(omdot * tt0 / (86400.0 * 365.25)))
                            / (180.0 / M_PI));
    const double gamma = static_cast<double>(model.numeric_or("GAMMA", 0.0L));

    double torb = 0.0;

    // Orbital jumps: accumulate across every active index i (BTJmodel.C).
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
            if (bpjph != nullptr && bpjph->is_set) {
                torb -= static_cast<double>(bpjph->value / f0);
            }
            if (bpja1 != nullptr && bpja1->is_set) {
                asini += static_cast<double>(bpja1->value);
            }
            if (bpjec != nullptr && bpjec->is_set) {
                ecc += static_cast<double>(bpjec->value);
            }
            if (bpjom != nullptr && bpjom->is_set) {
                omega += static_cast<double>(bpjom->value); /* Check units */
            }
            if (bpjpb != nullptr && bpjpb->is_set) {
                pb += static_cast<double>(bpjpb->value); /* Check units */
            }
        }
    }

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
    torb = -q + (2.0 * M_PI / pb) * q * r * s + torb;
    return static_cast<long_double>(torb);
}

} // namespace phametron
