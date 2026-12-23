// Plot module implementation — thin cpg* wrappers around the vendored
// C11 PGPLOT rewrite. Kept dependency-pure: only cpgplot.h enters here,
// so the rest of Phametron never sees a graphics header.

#include "phametron/plot/plot.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#if PHAMETRON_HAVE_PGPLOT
#include <cpgplot.h>
#endif

namespace phametron {

PlotKind parse_plot_kind(const std::string& text) {
    if (text == "time" || text.empty()) {
        return PlotKind::ResidualTime;
    }
    if (text == "freq" || text == "frequency") {
        return PlotKind::ResidualFreq;
    }
    PHAMETRON_THROW(InvalidArgument,
                    "unknown plot kind '{}' (expected 'time' or 'freq')", text);
}

bool plot_residuals(PlotKind                     kind,
                    const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    const std::string&           device,
                    const std::string&           pulsar_name) {
#if PHAMETRON_HAVE_PGPLOT
    // Collect the plotted sample first so the axis ranges are known before
    // the viewport is opened.
    std::vector<float> x, y; // cpg* takes float arrays
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        if (kind == PlotKind::ResidualTime) {
            x.push_back(static_cast<double>(toas[i].site_arrival_time.days));
        } else {
            x.push_back(toas[i].observing_frequency_mhz);
        }
        y.push_back(caches[i].residual.value * 1.0e6); // seconds -> microseconds
    }
    if (x.size() < 2) {
        PHAMETRON_LOG_WARN("plot", "need >= 2 non-deleted TOAs for a plot");
        return false;
    }
    double x_min = x.front(), x_max = x.front();
    double y_min = y.front(), y_max = y.front(); // doubles: padded ranges
    for (std::size_t i = 1; i < x.size(); ++i) {
        x_min = std::min(x_min, static_cast<double>(x[i]));
        x_max = std::max(x_max, static_cast<double>(x[i]));
        y_min = std::min(y_min, static_cast<double>(y[i]));
        y_max = std::max(y_max, static_cast<double>(y[i]));
    }
    // Symmetric padding so symbols at the frame edge stay visible.
    const double x_pad = 0.05 * (x_max - x_min + 1e-10);
    const double y_pad = 0.10 * (y_max - y_min + 1e-10);

    // cpgbeg(unit, device, nsubplots_x, nsubplots_y) — unit 0 lets PGPLOT
    // pick the Fortran unit; error file goes to stderr (1 = stdout).
    if (cpgbeg(0, device.c_str(), 1, 1) != 1) {
        PHAMETRON_LOG_ERROR("plot", "cannot open PGPLOT device '{}'", device);
        return false;
    }
    cpgsch(1.2);
    cpgslw(2);
    cpgsci(1);

    const std::string title =
        pulsar_name.empty() ? std::string("Phametron residuals")
                            : "Phametron residuals — " + pulsar_name;
    if (kind == PlotKind::ResidualTime) {
        cpgenv(x_min - x_pad, x_max + x_pad, y_min - y_pad, y_max + y_pad, 0, 0);
        cpglab("SAT (MJD)", "residual (microseconds)", title.c_str());
    } else {
        cpgenv(x_min - x_pad, x_max + x_pad, y_min - y_pad, y_max + y_pad, 0, 0);
        cpglab("observing frequency (MHz)", "residual (microseconds)", title.c_str());
    }

    // Symbols first, then a guide line through the points in time order.
    cpgsci(2); // red
    cpgpt(static_cast<int>(x.size()), x.data(), y.data(), 17); // filled circles
    if (kind == PlotKind::ResidualTime) {
        cpgsci(4); // blue
        cpgline(static_cast<int>(x.size()), x.data(), y.data());
    }
    cpgsci(1);

    cpgend();
    PHAMETRON_LOG_INFO("plot", "wrote {} ({} points) to {}",
                       kind == PlotKind::ResidualTime ? "residual vs time"
                                                      : "residual vs frequency",
                       x.size(), device);
    return true;
#else
    (void)kind; (void)toas; (void)caches; (void)device; (void)pulsar_name;
    PHAMETRON_LOG_ERROR("plot", "built without PGPLOT — point PHAMETRON_PGPLOT_DIR "
                        "at phasar's third_party/pgplot and reconfigure");
    return false;
#endif
}

} // namespace phametron
