#pragma once

// TEMPO2 averageData plugin engine — full per-stride port of
// plugin/averageData_plug.C:
//   - reads the stride's par/tim files fresh (raw SAT selection),
//   - writes short.tim with the selected TOAs (reference format),
//   - re-reads short.tim, runs the pre-process subset (par TOFFSET/noise/
//     flag time offsets/FJUMP) and re-epochs to the mean selected SAT
//     (the reference formats the epoch as %.5f before preProcess),
//   - fits the zero offset (+ F0 with -fitf0) twice on recomputed residuals,
//   - adds the pseudo TOA at the mean SAT, iterates its SAT by
//     -(residual-offset)/86400 three times, and writes strideN / strideN.res,
//   - returns the fields needed for the avpts.tim line plus addFlag values.

#include <cstdint>
#include <string>
#include <vector>

namespace phametron {

struct AverageDataStrideRequest {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
    bool fit_f0 = false;
    int stride_index = 0;
    /// Optional per-stride par/tim paths; empty uses the host's current files.
    std::string par_path;
    std::string tim_path;
    /// Directory for short.tim / strideN.res / strideN diagnostics.
    std::string output_dir = ".";
    /// Flag IDs whose values are read from the first selected TOA.
    std::vector<std::string> add_flags;
};

struct AverageDataStrideResult {
    long double sat_mjd = 0.0L;           ///< final pseudo TOA SAT (days)
    double freq_mhz = 0.0;                ///< closest selected TOA's frequency
    double error_us = 0.0;                ///< pseudo TOA error (us)
    uint32_t nfit = 0;                    ///< -nfit value
    std::string site;                     ///< closest selected TOA's observatory
    std::vector<std::string> flag_values; ///< add_flags values ("unknown" fallback)
};

/// Run one averageData stride (see header comment). `request.par_path` and
/// `request.tim_path` must resolve (relative paths are used as-is, matching
/// the reference's fopen()). Throws phametron::Error on failure.
AverageDataStrideResult run_average_data_stride(const AverageDataStrideRequest& request);

} // namespace phametron
