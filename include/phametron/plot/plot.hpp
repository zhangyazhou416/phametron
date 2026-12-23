#pragma once

// Plot module — residual diagnostics rendered through the C11 PGPLOT
// rewrite vendored in the sister project (../phasar/third_party/pgplot).
// This is the M5 plot subset of TEMPO2's `plk`: residual-vs-time and
// residual-vs-frequency scatter plots. PostScript devices work everywhere;
// X11/SDL devices appear when the platform provides them.

#include "phametron/model/toa.hpp"

#include <string>

namespace phametron {

/// Plot kind selector for the `--plot` CLI option.
enum class PlotKind {
    ResidualTime,  ///< residual (μs) vs SAT (MJD)
    ResidualFreq,  ///< residual (μs) vs observing frequency (MHz)
};

/// Parse `time` / `freq` (default ResidualTime). Throws UsageError on an
/// unknown kind so typos surface immediately.
PlotKind parse_plot_kind(const std::string& text);

/// Open `device` (TEMPO2/PGPLOT syntax, e.g. "/tmp/out.ps/cps" or
/// "out.ps/ps"), draw the requested residual plot for the non-deleted TOAs,
/// and close. Returns false when PGPLOT was unavailable at configure time.
bool plot_residuals(PlotKind                     kind,
                    const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    const std::string&           device,
                    const std::string&           pulsar_name);

} // namespace phametron
