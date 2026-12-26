// Plot module implementation — thin cpg* wrappers around the vendored
// C11 PGPLOT rewrite. Kept dependency-pure: only cpgplot.h enters here,
// so the rest of Phametron never sees a graphics header.

#include "phametron/plot/plot.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cpgplot.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace phametron {

PlotKind parse_plot_kind(const std::string& text)
{
    if (text == "time" || text.empty()) {
        return PlotKind::ResidualTime;
    }
    if (text == "freq" || text == "frequency") {
        return PlotKind::ResidualFreq;
    }
    PHAMETRON_THROW(InvalidArgument,
                    "unknown plot kind '{}' (expected 'time' or 'freq')",
                    text);
}

bool plot_residuals(PlotKind kind,
                    const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    const std::string& device,
                    const std::string& pulsar_name)
{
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

    const std::string title = pulsar_name.empty()
                                  ? std::string("Phametron residuals")
                                  : "Phametron residuals — " + pulsar_name;
    if (kind == PlotKind::ResidualTime) {
        cpgenv(x_min - x_pad, x_max + x_pad, y_min - y_pad, y_max + y_pad, 0, 0);
        cpglab("SAT (MJD)", "residual (microseconds)", title.c_str());
    } else {
        cpgenv(x_min - x_pad, x_max + x_pad, y_min - y_pad, y_max + y_pad, 0, 0);
        cpglab("observing frequency (MHz)", "residual (microseconds)", title.c_str());
    }

    // Symbols first, then a guide line through the points in time order.
    cpgsci(2);                                                 // red
    cpgpt(static_cast<int>(x.size()), x.data(), y.data(), 17); // filled circles
    if (kind == PlotKind::ResidualTime) {
        cpgsci(4); // blue
        cpgline(static_cast<int>(x.size()), x.data(), y.data());
    }
    cpgsci(1);

    cpgend();
    PHAMETRON_LOG_INFO("plot",
                       "wrote {} ({} points) to {}",
                       kind == PlotKind::ResidualTime ? "residual vs time"
                                                      : "residual vs frequency",
                       x.size(),
                       device);
    return true;
}

bool plot_multi_residuals(const std::vector<ResidualPanel>& panels,
                          const ResidualPlotOptions& options)
{
    if (panels.empty()) {
        PHAMETRON_LOG_WARN("plot", "plot_multi_residuals: no panels");
        return false;
    }
    int n_panels = 0;
    for (const ResidualPanel& panel : panels) {
        if (!panel.x.empty() && panel.x.size() == panel.y.size()) {
            ++n_panels;
        }
    }
    if (n_panels == 0) {
        PHAMETRON_LOG_WARN("plot", "plot_multi_residuals: no points to plot");
        return false;
    }
    if (cpgbeg(0, options.device.c_str(), 1, 1) != 1) {
        PHAMETRON_LOG_ERROR("plot", "cannot open PGPLOT device '{}'", options.device);
        return false;
    }
    cpgsch(options.font_size);
    cpgscf(2);
    cpgslw(2);
    cpgask(0);

    const double left = 0.13;
    const double right = 0.82;
    const double bottom = 0.12;
    const double top = 0.93;
    const double span = (top - bottom) / static_cast<double>(n_panels);
    int panel_index = 0;
    if (options.overlay) {
        double x_min = std::numeric_limits<double>::max();
        double x_max = std::numeric_limits<double>::lowest();
        double y_min = std::numeric_limits<double>::max();
        double y_max = std::numeric_limits<double>::lowest();
        for (const ResidualPanel& panel : panels) {
            if (panel.x.empty() || panel.x.size() != panel.y.size()) {
                continue;
            }
            for (std::size_t i = 0; i < panel.x.size(); ++i) {
                x_min = std::min(x_min, panel.x[i]);
                x_max = std::max(x_max, panel.x[i]);
                y_min = std::min(y_min, panel.y[i]);
                y_max = std::max(y_max, panel.y[i]);
                if (options.error_bars && panel.yerr.size() == panel.y.size()) {
                    y_min = std::min(y_min, panel.y[i] - panel.yerr[i]);
                    y_max = std::max(y_max, panel.y[i] + panel.yerr[i]);
                }
            }
        }
        if (options.x_range_set) {
            x_min = options.x_min;
            x_max = options.x_max;
        }
        if (options.y_range_set) {
            y_min = options.y_min;
            y_max = options.y_max;
        }
        const double x_pad = 0.05 * (x_max - x_min + 1e-10);
        const double y_pad = 0.10 * (y_max - y_min + 1e-10);
        if (!options.x_range_set) {
            x_min -= x_pad;
            x_max += x_pad;
        }
        if (!options.y_range_set) {
            y_min -= y_pad;
            y_max += y_pad;
        }
        cpgsvp(left, right, bottom, top);
        cpgswin(x_min, x_max, y_min, y_max);
        cpgsls(1);
        cpgsci(1);
        cpgbox("BCNST", 0.0, 0, "BCNST", 0.0, 0);
        int colour_index = 0;
        for (const ResidualPanel& panel : panels) {
            if (panel.x.empty() || panel.x.size() != panel.y.size()) {
                continue;
            }
            std::vector<float> px;
            std::vector<float> py;
            std::vector<float> py1;
            std::vector<float> py2;
            for (std::size_t i = 0; i < panel.x.size(); ++i) {
                px.push_back(static_cast<float>(panel.x[i]));
                py.push_back(static_cast<float>(panel.y[i]));
                if (panel.yerr.size() == panel.x.size()) {
                    py1.push_back(static_cast<float>(panel.y[i] - panel.yerr[i]));
                    py2.push_back(static_cast<float>(panel.y[i] + panel.yerr[i]));
                }
            }
            cpgsci((colour_index % 5) + 1);
            cpgsch(options.point_size);
            cpgpt(static_cast<int>(px.size()), px.data(), py.data(), options.point_style);
            cpgsch(options.font_size);
            if (options.error_bars && py1.size() == px.size()) {
                cpgerry(static_cast<int>(px.size()),
                        px.data(),
                        py1.data(),
                        py2.data(),
                        1);
            }
            cpgsvp(right + 0.01,
                   0.99,
                   bottom + (top - bottom) * (1.0 - (colour_index + 1) / 10.0),
                   bottom + (top - bottom) * (1.0 - colour_index / 10.0));
            cpgswin(0.0, 1.0, 0.0, 1.0);
            cpgsch(1.0);
            cpgtext(0.0, 0.5, panel.label.c_str());
            cpgsch(options.font_size);
            ++colour_index;
        }
        cpgsci(1);
        if (!options.x_label.empty() || !options.y_label.empty()) {
            cpgsvp(left, right, bottom, top);
            cpgswin(0.0, 1.0, 0.0, 1.0);
            cpglab(options.x_label.c_str(), options.y_label.c_str(), "");
        }
        if (!options.no_title && !options.title.empty()) {
            cpgsvp(0.0, 1.0, 0.0, 1.0);
            cpgswin(0.0, 1.0, 0.0, 1.0);
            cpgsch(options.font_size);
            cpgtext(left, 0.965, options.title.c_str());
        }
        cpgend();
        return true;
    }
    for (const ResidualPanel& panel : panels) {
        if (panel.x.empty() || panel.x.size() != panel.y.size()) {
            continue;
        }
        double x_min = panel.x[0];
        double x_max = panel.x[0];
        double y_min = panel.y[0];
        double y_max = panel.y[0];
        if (panel.yerr.size() == panel.y.size()) {
            y_min -= panel.yerr[0];
            y_max += panel.yerr[0];
        }
        for (std::size_t i = 1; i < panel.x.size(); ++i) {
            x_min = std::min(x_min, panel.x[i]);
            x_max = std::max(x_max, panel.x[i]);
            y_min = std::min(y_min, panel.y[i]);
            y_max = std::max(y_max, panel.y[i]);
            if (panel.yerr.size() == panel.y.size() && options.error_bars) {
                y_min = std::min(y_min, panel.y[i] - panel.yerr[i]);
                y_max = std::max(y_max, panel.y[i] + panel.yerr[i]);
            }
        }
        if (options.x_range_set) {
            x_min = options.x_min;
            x_max = options.x_max;
        }
        if (options.y_range_set) {
            y_min = options.y_min;
            y_max = options.y_max;
        }
        const double x_pad = 0.05 * (x_max - x_min + 1e-10);
        const double y_pad = 0.10 * (y_max - y_min + 1e-10);
        if (!options.x_range_set) {
            x_min -= x_pad;
            x_max += x_pad;
        }
        if (!options.y_range_set) {
            y_min -= y_pad;
            y_max += y_pad;
        }
        const double y0 = bottom + static_cast<double>(n_panels - 1 - panel_index) * span;
        const double y1 = y0 + span * 0.92;
        cpgsvp(left, right, y0, y1);
        cpgswin(x_min, x_max, y_min, y_max);
        cpgsls(1);
        cpgsci(1);
        cpgbox("BCNST", 0.0, 0, "BCNST", 0.0, 0);

        // Points grouped into the reference's five observing-frequency bands
        // (colours 1..5); points without frequency data use colour 2.
        const bool use_bands =
            panel.freq_mhz.size() == panel.x.size() && !panel.freq_mhz.empty();
        for (int colour = 0; colour < (use_bands ? 5 : 1); ++colour) {
            std::vector<float> px;
            std::vector<float> py;
            std::vector<float> py1;
            std::vector<float> py2;
            for (std::size_t i = 0; i < panel.x.size(); ++i) {
                bool match = true;
                if (use_bands) {
                    const double f = panel.freq_mhz[i];
                    if (colour == 0) {
                        match = f <= 500.0;
                    } else if (colour == 1) {
                        match = f > 500.0 && f <= 1000.0;
                    } else if (colour == 2) {
                        match = f > 1000.0 && f <= 1500.0;
                    } else if (colour == 3) {
                        match = f > 1500.0 && f <= 3300.0;
                    } else {
                        match = f > 3300.0;
                    }
                }
                if (!match) {
                    continue;
                }
                px.push_back(static_cast<float>(panel.x[i]));
                py.push_back(static_cast<float>(panel.y[i]));
                if (panel.yerr.size() == panel.x.size()) {
                    py1.push_back(static_cast<float>(panel.y[i] - panel.yerr[i]));
                    py2.push_back(static_cast<float>(panel.y[i] + panel.yerr[i]));
                }
            }
            if (px.empty()) {
                continue;
            }
            cpgsci(use_bands ? colour + 1 : 2);
            cpgsch(options.point_size);
            cpgpt(static_cast<int>(px.size()), px.data(), py.data(), options.point_style);
            cpgsch(options.font_size);
            if (options.error_bars && py1.size() == px.size()) {
                cpgerry(static_cast<int>(px.size()),
                        px.data(),
                        py1.data(),
                        py2.data(),
                        1);
            }
        }
        cpgsci(1);

        // Pulsar label in the right-hand margin.
        cpgsvp(right + 0.01, 0.99, y0, y1);
        cpgswin(0.0, 1.0, 0.0, 1.0);
        cpgsch(1.0);
        cpgtext(0.0, 0.5, panel.label.c_str());
        cpgsch(options.font_size);
        ++panel_index;
    }

    if (!options.x_label.empty() || !options.y_label.empty()) {
        cpgsvp(left, right, bottom, top);
        cpgswin(0.0, 1.0, 0.0, 1.0);
        cpglab(options.x_label.c_str(), options.y_label.c_str(), "");
    }
    if (!options.no_title && !options.title.empty()) {
        cpgsvp(0.0, 1.0, 0.0, 1.0);
        cpgswin(0.0, 1.0, 0.0, 1.0);
        cpgsch(options.font_size);
        cpgtext(left, 0.965, options.title.c_str());
    }
    cpgend();
    return true;
}

} // namespace phametron
