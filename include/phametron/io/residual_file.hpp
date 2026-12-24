#pragma once

// The classic residuals.dat output file (CLI `-residuals`), one line per
// TOA. The format is the community-standard layout the reference engine
// writes (textOutput.C), reproduced column-for-column so scripts that diff
// residuals files work unchanged.

#include "phametron/core/long_double.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// residuals.dat: one line per TOA, `%.10g %.10g %.10g` =
/// (bat − PEPOCH) [days], residual [s], toaErr×1e-6 [s].
/// Written for every TOA including deleted ones (the reference loop runs
/// over all observations).
/// @param pepoch_days PEPOCH MJD (the subtraction the format implies)
void write_residuals_file(const std::vector<ToaInput>& toas,
                          const std::vector<ToaCache>& caches,
                          long_double pepoch_days,
                          const std::string& path);

/// The `--resid` layout: `freq sat residual err site` (MHz, MJD, s, us,
/// site code), one line per non-deleted TOA.
void write_resid_file(const std::vector<ToaInput>& toas,
                      const std::vector<ToaCache>& caches,
                      const std::string& path);

} // namespace phametron
