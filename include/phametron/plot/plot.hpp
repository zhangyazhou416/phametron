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
    ResidualTime, ///< residual (μs) vs SAT (MJD)
    ResidualFreq, ///< residual (μs) vs observing frequency (MHz)
};

/// Parse `time` / `freq` (default ResidualTime). Throws UsageError on an
/// unknown kind so typos surface immediately.
PlotKind parse_plot_kind(const std::string& text);

/// Open `device` (TEMPO2/PGPLOT syntax, e.g. "/tmp/out.ps/cps" or
/// "out.ps/ps"), draw the requested residual plot for the non-deleted TOAs,
/// and close. Returns false when PGPLOT was unavailable at configure time.
bool plot_residuals(PlotKind kind,
                    const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    const std::string& device,
                    const std::string& pulsar_name);

/// One panel for the multi-pulsar / graphical-plugin plots. x and y are
/// already in display units; yerr is the error-bar half width in the same
/// units (empty = no error bars). freq_mhz drives the reference's five
/// frequency colour bands (<=500, <=1000, <=1500, <=3300, >3300 MHz).
struct ResidualPanel {
    std::string label;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> yerr;
    std::vector<double> freq_mhz;
};

struct ResidualPlotOptions {
    std::string device = "/xs";
    std::string x_label;
    std::string y_label = "Residual";
    bool x_range_set = false;
    bool y_range_set = false;
    double x_min = 0.0;
    double x_max = 0.0;
    double y_min = 0.0;
    double y_max = 0.0;
    float font_size = 1.2f;
    float point_size = 1.0f;
    int point_style = 17;
    bool error_bars = true;
    bool overlay = false; ///< draw all panels on one pair of axes
    bool no_title = false;
    std::string title;
};

/// Draw stacked residual panels (TEMPO2 plotMany / graphical-plugin style)
/// through PGPLOT. Returns false when PGPLOT is unavailable or the device
/// cannot be opened.
bool plot_multi_residuals(const std::vector<ResidualPanel>& panels,
                          const ResidualPlotOptions& options);

} // namespace phametron
