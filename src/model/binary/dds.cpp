// DDS binary orbit model — faithful port of TEMPO2 DDSmodel.C: the DD
// orbit with the SHAPMAX parametrisation of the Shapiro delay
// (sdds = 1 - exp(-shapmax) in place of sin(i); dr/dth zeroed). The delay
// path is the shared DD core with the sdds substitution — identical
// statement order to DDSmodel.C.
//
// Reference: Damour & Deruelle 1986 with the Shapiro parametrisation used
// for near-edge-on systems (e.g. Kramer et al. 2006, Science 314, 97).

#include "phametron/model/binary/dds.hpp"
#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/timing_model.hpp"

#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDSModel::delay_seconds(const TimingContext& ctx) const {
    const TimingModel& model = ctx.model;
    // DDSmodel.C: si is NOT read from SINI; sdds = 1 - exp(-shapmax) takes
    // its place in the brace term.
    const long_double shapmax = model.numeric_or("SHAPMAX", 0.0L);
    const long_double sdds = 1.0 - std::exp(-1.0 * shapmax);
    // DDSmodel.C: m2 = am2*SUNMASS, same scaling as DD.
    const long_double sunmass = 4.925490947e-6;
    const long_double m2 = model.numeric_or("M2", 0.0L) * sunmass;
    return dd_delay_core(model, ctx.cache.barycentric_arrival_time,
                         sdds, m2, 0.0L, 0.0L);
}

} // namespace phametron
