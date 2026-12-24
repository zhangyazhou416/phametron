// DD binary orbit model — faithful port of TEMPO2 DDmodel.C, plus the
// shared DD-family core (dd_delay_core) reused by DDH (H3/STIG-derived
// si/m2). Precision note: DDmodel.C declares every intermediate as
// `longdouble`, so the core keeps long double arithmetic throughout.
//
// Reference: Damour & Deruelle 1986, Ann. Inst. H. Poincare 44, 263
// (equations cited inline as "DD Eq.").

#include "phametron/model/binary/dd.hpp"
#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    // DDmodel.C: m2 = am2 * SUNMASS (SUNMASS = 4.925490947e-6 declared
    // inside DDmodel.C); the core expects the TSUN-scaled value.
    const long_double sunmass = 4.925490947e-6;
    return dd_delay_core(model,
                         ctx.cache.barycentric_arrival_time,
                         model.numeric_or("SINI", 0.0L),
                         model.numeric_or("M2", 0.0L) * sunmass,
                         model.numeric_or("DR", 0.0L),
                         model.numeric_or("DTH", 0.0L));
}

} // namespace phametron
