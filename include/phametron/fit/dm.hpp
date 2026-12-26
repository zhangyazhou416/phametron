#pragma once

// TEMPO2 dm plugin engine: per-stride DM fit over fresh par/tim files
// (plugin/dm_plug.C). Each stride re-reads par/tim, re-epochs to the stride
// centre, fits DM (+ optional F0) within the window bounds and returns the
// fitted DM value/error for dmvals.dat.

#include <string>

namespace phametron {

struct DmStrideRequest {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
    bool fit_f0 = false;
    unsigned int stride_index = 0;
    std::string par_path;
    std::string tim_path;
};

struct DmStrideResult {
    double epoch_mjd = 0.0;
    double dm = 0.0;
    double dm_error = 0.0;
    unsigned int nfit = 0; ///< number of fit data rows (reference nFit)
};

/// Run one DM stride. Throws phametron::Error on failure.
DmStrideResult run_dm_stride(const DmStrideRequest& request);

} // namespace phametron
