#pragma once

// autoDM grid generation — port of TEMPO2 plugin/autoDM_plug.C +
// constraints.C autosetDMCM / matrixDMConstraintWeights.
//
// Builds the DM and CM table epochs for a data span, prunes under-constrained
// epochs using the least-squares covariance weights, and configures the model
// with DMMODEL DM (fit flag 1), MODE 1 and the four DMMODEL constraints
// (mean DM, CM order 0/1/2).

#include "phametron/model/toa.hpp"

#include <vector>

namespace phametron {

class TimingModel;

/// Configure a DMMODEL grid on `model` from the TOA sequence and residual
/// caches. `dm_dt`/`cm_dt` are grid spacings in days; `mode` is 1 (fit the
/// span to a whole number of DM intervals) or 2 (adjust spacings to the
/// span). Throws phametron::Error on invalid input (no TOAs, singular grid).
void configure_auto_dm(TimingModel& model,
                       const std::vector<ToaInput>& toas,
                       const std::vector<ToaCache>& caches,
                       double dm_dt,
                       double cm_dt,
                       int mode);

} // namespace phametron
