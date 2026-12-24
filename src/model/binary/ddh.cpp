// DDH binary orbit model — faithful port of TEMPO2 DDHmodel.C: the DD
// orbit with the FW10 harmonic Shapiro parametrisation. The delay path is
// byte-for-byte the DD core (DDHmodel.C is a copy of DDmodel.C with dr/dth
// zeroed and si/m2 derived from H3/STIG); the shared core makes that
// identity structural rather than incidental.
//
// Requires both H3 and STIG (DDHmodel.C exits otherwise).
// Reference: Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/dd_core.hpp"
#include "phametron/model/binary/ddh.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

long_double DDHModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const ParameterValue* h3 = model.find_parameter("H3");
    const ParameterValue* stig = model.find_parameter("STIG");
    if (h3 == nullptr || !h3->is_set || stig == nullptr || !stig->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "the DDH model requires both H3 and STIG in the .par file");
    }

    // FW10 Eq. 22 and Eq. 20 (DDHmodel.C verbatim). NB: m2 = h3/stig^3 is
    // ALREADY in TSUN units — DDHmodel.C uses it directly without the
    // am2*SUNMASS scaling the plain DD model applies.
    const long_double stig_val = stig->value;
    const long_double si = 2.0 * stig_val / (1.0 + std::pow(stig_val, 2.0));
    const long_double m2 = h3->value / std::pow(stig_val, 3.0); // Shapiro r

    // dr/dth zeroed in DDHmodel.C ("WHAT SHOULD THESE BE SET TO?").
    return dd_delay_core(model, ctx.cache.barycentric_arrival_time, si, m2, 0.0L, 0.0L);
}

} // namespace phametron
