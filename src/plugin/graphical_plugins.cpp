// TEMPO2 graphical plugin ports (non-interactive PGPLOT subset):
//   - plotMany: stacked residual panels for one or more pulsars
//   - plk / quickplot: residual plots (time/frequency/serial/year, pre/post,
//     -ms/-us/-ns/-min/-period units, -grdev device, -lockx/-locky, -publish)
//   - splk: stacked postfit residual panels for one or more pulsars
// The full interactive PGPLOT key/mouse menus of the reference plk/quickplot/
// splk plugins are not ported; plots are rendered once and closed.

#include "builtin_plugins.hpp"

#include "phametron/plot/plot.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

const pham_toa_extras_v1* extras_of(const pham_dataset_v1* dataset)
{
    if (dataset == nullptr || dataset->struct_size < sizeof(pham_dataset_v1)) {
        return nullptr;
    }
    const pham_toa_extras_v1* extras = dataset->extras;
    if (extras == nullptr
        || extras->struct_size < static_cast<uint32_t>(sizeof(pham_toa_extras_v1))) {
        return nullptr;
    }
    return extras;
}

double param_value(const pham_host_v1* host,
                   const char* name,
                   double fallback,
                   bool* is_set = nullptr)
{
    if (host != nullptr && host->get_parameter != nullptr) {
        pham_parameter_v1 parameter{};
        if (host->get_parameter(host->parameter_user_data, name, &parameter) != 0) {
            if (is_set != nullptr) {
                *is_set = parameter.is_set;
            }
            return static_cast<double>(parameter.value);
        }
    }
    if (is_set != nullptr) {
        *is_set = false;
    }
    return fallback;
}

double
bat_at(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->bat_mjd != nullptr) {
        return static_cast<double>(extras->bat_mjd[i]);
    }
    return dataset->bat_mjd != nullptr ? dataset->bat_mjd[i] : 0.0;
}

double residual_at(const pham_dataset_v1* dataset,
                   const pham_toa_extras_v1* extras,
                   uint32_t i,
                   bool prefit)
{
    if (prefit && extras != nullptr && extras->prefit_residual_seconds != nullptr) {
        return static_cast<double>(extras->prefit_residual_seconds[i]);
    }
    if (extras != nullptr && extras->residual_seconds != nullptr) {
        return static_cast<double>(extras->residual_seconds[i]);
    }
    return dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
}

double
error_at(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->error_seconds != nullptr) {
        return extras->error_seconds[i];
    }
    return dataset->error_seconds != nullptr ? dataset->error_seconds[i] : 0.0;
}

double freq_at(const pham_dataset_v1* dataset, uint32_t i)
{
    return dataset->freq_mhz != nullptr ? dataset->freq_mhz[i] : 0.0;
}

double mjd_to_year(double mjd) { return 2000.0 + (mjd - 51544.5) / 365.25; }

struct PlotManyOptions {
    std::string device = "/vps";
    double centre_mjd = 54500.0;
    float font_size = 1.2f;
    float point_size = 1.0f;
    int point_style = 16;
    bool plot_us = false;
    bool error_bars = true;
    bool reverse = false;
    bool minx_set = false;
    bool maxx_set = false;
    bool miny_set = false;
    bool maxy_set = false;
    double minx = 0.0;
    double maxx = 0.0;
    double miny = 0.0;
    double maxy = 0.0;
    std::vector<double> scales;
};

struct PlotManyState {
    std::vector<phametron::ResidualPanel> panels;
    PlotManyOptions options;
};

PlotManyState& plot_many_state()
{
    static PlotManyState state;
    return state;
}

struct SplkOptions {
    std::string device = "/xs";
    bool overlay = false;
};

struct SplkState {
    std::vector<phametron::ResidualPanel> panels;
    SplkOptions options;
};

SplkState& splk_state()
{
    static SplkState state;
    return state;
}

phametron::ResidualPanel make_panel(const pham_dataset_v1* dataset,
                                    const pham_host_v1* host,
                                    const std::string& label,
                                    int x_kind,
                                    double centre_mjd,
                                    bool prefit,
                                    double factor,
                                    bool remove_mean)
{
    phametron::ResidualPanel panel;
    panel.label = label;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    (void)host;
    const uint32_t n = dataset->n_toas;
    double mean = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
            continue;
        }
        double x = 0.0;
        switch (x_kind) {
        case 5:
            x = static_cast<double>(panel.x.size() + 1);
            break;
        case 7:
            x = freq_at(dataset, i);
            break;
        case 10:
            x = mjd_to_year(bat_at(dataset, extras, i));
            break;
        case 3:
        default:
            x = bat_at(dataset, extras, i) - centre_mjd;
            break;
        }
        const double y = residual_at(dataset, extras, i, prefit) * factor;
        panel.x.push_back(x);
        panel.y.push_back(y);
        panel.yerr.push_back(error_at(dataset, extras, i) * std::fabs(factor));
        panel.freq_mhz.push_back(freq_at(dataset, i));
        mean += y;
    }
    if (remove_mean && !panel.y.empty()) {
        mean /= static_cast<double>(panel.y.size());
        for (double& value : panel.y) {
            value -= mean;
        }
    }
    return panel;
}

int run_plot_many(const pham_host_v1* host,
                  const pham_dataset_v1* dataset,
                  const char* output_dir)
{
    (void)output_dir;
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    PlotManyState& state = plot_many_state();
    if (host->batch_index == 0) {
        state.panels.clear();
        state.options = PlotManyOptions{};
    }
    PlotManyOptions& options = state.options;
    const int argc = host->argc;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        auto next = [&]() -> const char* {
            if (i + 1 >= argc || host->argv[i + 1] == nullptr) {
                return nullptr;
            }
            return host->argv[++i];
        };
        if (std::strcmp(arg, "-f") == 0) {
            next();
            next();
        } else if (std::strcmp(arg, "-overlay") == 0) {
            next(); // accepted; panels are always stacked here
        } else if (std::strcmp(arg, "-dcf") == 0) {
            next();
        } else if (std::strcmp(arg, "-g") == 0) {
            if (const char* value = next()) {
                options.device = value;
            }
        } else if (std::strcmp(arg, "-h") == 0) {
            std::printf("plotMany: -g device [-plotus] [-centremjd mjd|-1] "
                        "[-scale v] [-minx/-maxx/-miny/-maxy v] "
                        "[-fontsize v] [-ptsize v] [-ptstyle n] [-reverse] "
                        "[-noerror]\n");
            return 0;
        } else if (std::strcmp(arg, "-scale") == 0) {
            if (const char* value = next()) {
                options.scales.push_back(std::atof(value));
            }
        } else if (std::strcmp(arg, "-fontsize") == 0) {
            if (const char* value = next()) {
                options.font_size = static_cast<float>(std::atof(value));
            }
        } else if (std::strcmp(arg, "-ptstyle") == 0) {
            if (const char* value = next()) {
                options.point_style = std::atoi(value);
            }
        } else if (std::strcmp(arg, "-ptsize") == 0) {
            if (const char* value = next()) {
                options.point_size = static_cast<float>(std::atof(value));
            }
        } else if (std::strcmp(arg, "-miny") == 0) {
            if (const char* value = next()) {
                options.miny = std::atof(value);
                options.miny_set = true;
            }
        } else if (std::strcmp(arg, "-maxy") == 0) {
            if (const char* value = next()) {
                options.maxy = std::atof(value);
                options.maxy_set = true;
            }
        } else if (std::strcmp(arg, "-minx") == 0) {
            if (const char* value = next()) {
                options.minx = std::atof(value);
                options.minx_set = true;
            }
        } else if (std::strcmp(arg, "-maxx") == 0) {
            if (const char* value = next()) {
                options.maxx = std::atof(value);
                options.maxx_set = true;
            }
        } else if (std::strcmp(arg, "-reverse") == 0) {
            options.reverse = true;
        } else if (std::strcmp(arg, "-centremjd") == 0) {
            if (const char* value = next()) {
                options.centre_mjd = std::atof(value);
            }
        } else if (std::strcmp(arg, "-plotus") == 0) {
            options.plot_us = true;
        } else if (std::strcmp(arg, "-noerror") == 0) {
            options.error_bars = false;
        } else if (std::strcmp(arg, "-fracX") == 0 || std::strcmp(arg, "-fracx") == 0
                   || std::strcmp(arg, "-labelSize") == 0
                   || std::strcmp(arg, "-labelsize") == 0) {
            next(); // layout parameters: accepted; fixed layout in this port
        }
    }

    const std::size_t model_index =
        host->batch_count > 1 ? static_cast<std::size_t>(host->batch_index) : 0;
    double factor = 1.0e6;
    if (!options.scales.empty() && model_index < options.scales.size()) {
        factor *= options.scales[model_index];
    }
    const bool use_year = options.centre_mjd == -1.0;
    phametron::ResidualPanel panel =
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   use_year ? 10 : 3,
                   options.centre_mjd,
                   false,
                   factor,
                   true);
    state.panels.push_back(std::move(panel));

    const bool is_last =
        host->batch_count <= 1 || host->batch_index + 1 >= host->batch_count;
    if (!is_last) {
        return 0;
    }
    std::vector<phametron::ResidualPanel> panels = state.panels;
    if (options.reverse) {
        std::reverse(panels.begin(), panels.end());
    }
    phametron::ResidualPlotOptions plot_options;
    plot_options.device = options.device;
    plot_options.x_label =
        use_year ? "Year"
                 : ("MJD - " + std::to_string(static_cast<int>(options.centre_mjd)));
    plot_options.y_label =
        options.plot_us ? "Residual (microseconds)" : "Residual (seconds)";
    if (options.minx_set) {
        plot_options.x_range_set = true;
        plot_options.x_min = options.minx;
    }
    if (options.maxx_set) {
        plot_options.x_range_set = true;
        plot_options.x_max = options.maxx;
    }
    if (options.miny_set) {
        plot_options.y_range_set = true;
        plot_options.y_min = options.miny;
    }
    if (options.maxy_set) {
        plot_options.y_range_set = true;
        plot_options.y_max = options.maxy;
    }
    plot_options.font_size = options.font_size;
    plot_options.point_size = options.point_size;
    plot_options.point_style = options.point_style;
    plot_options.error_bars = options.error_bars;
    state.panels.clear();
    if (!phametron::plot_multi_residuals(panels, plot_options)) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "plotMany: failed to draw plot");
        }
        return 2;
    }
    return 0;
}

struct PlkOptions {
    std::string device = "/xs";
    int xplot = 3;
    int yplot = 2;
    double factor = 1.0;
    std::string unit_label = "seconds";
    bool no_head = false;
    bool publish = false;
    bool lockx = false;
    bool locky = false;
    float lockx1 = 0.0f;
    float lockx2 = 0.0f;
    float locky1 = 0.0f;
    float locky2 = 0.0f;
};

int parse_plk_args(const pham_host_v1* host, PlkOptions& options, const char* plugin_name)
{
    const int argc = host->argc;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        auto next = [&]() -> const char* {
            if (i + 1 >= argc || host->argv[i + 1] == nullptr) {
                return nullptr;
            }
            return host->argv[++i];
        };
        if (std::strcmp(arg, "-f") == 0) {
            const char* par = next();
            if (par == nullptr) {
                return -1;
            }
            if (i + 1 < argc && host->argv[i + 1] != nullptr
                && host->argv[i + 1][0] != '-') {
                next();
            }
        } else if (std::strcmp(arg, "-grdev") == 0 || std::strcmp(arg, "-g") == 0) {
            if (const char* value = next()) {
                options.device = value;
            }
        } else if (std::strcmp(arg, "-xplot") == 0) {
            if (const char* value = next()) {
                options.xplot = std::atoi(value);
            }
        } else if (std::strcmp(arg, "-yplot") == 0) {
            if (const char* value = next()) {
                options.yplot = std::atoi(value);
            }
        } else if (std::strcmp(arg, "-ms") == 0) {
            options.factor = 1.0e3;
            options.unit_label = "ms";
        } else if (std::strcmp(arg, "-us") == 0) {
            options.factor = 1.0e6;
            options.unit_label = "microseconds";
        } else if (std::strcmp(arg, "-ns") == 0) {
            options.factor = 1.0e9;
            options.unit_label = "ns";
        } else if (std::strcmp(arg, "-min") == 0) {
            options.factor = 1.0 / 60.0;
            options.unit_label = "minutes";
        } else if (std::strcmp(arg, "-period") == 0) {
            const double f0 = param_value(host, "F0", 0.0);
            options.factor = f0 != 0.0 ? f0 : 1.0;
            options.unit_label = "pulse periods";
        } else if (std::strcmp(arg, "-publish") == 0) {
            options.publish = true;
        } else if (std::strcmp(arg, "-image") == 0) {
            options.publish = true;
        } else if (std::strcmp(arg, "-nohead") == 0) {
            options.no_head = true;
        } else if (std::strcmp(arg, "-lockx") == 0) {
            const char* a = next();
            const char* b = next();
            if (a != nullptr && b != nullptr) {
                options.lockx = true;
                options.lockx1 = static_cast<float>(std::atof(a));
                options.lockx2 = static_cast<float>(std::atof(b));
            }
        } else if (std::strcmp(arg, "-locky") == 0) {
            const char* a = next();
            const char* b = next();
            if (a != nullptr && b != nullptr) {
                options.locky = true;
                options.locky1 = static_cast<float>(std::atof(a));
                options.locky2 = static_cast<float>(std::atof(b));
            }
        } else if (std::strcmp(arg, "-h") == 0 || std::strcmp(arg, "--help") == 0) {
            std::printf("%s: -grdev <device> [-xplot n] [-yplot n] "
                        "[-ms|-us|-ns|-min|-period] [-publish] [-nohead] "
                        "[-lockx a b] [-locky a b]\n",
                        plugin_name);
            return 1;
        } else if (std::strcmp(arg, "-menu") == 0 || std::strcmp(arg, "-setup") == 0
                   || std::strcmp(arg, "-bands") == 0 || std::strcmp(arg, "-colour") == 0
                   || std::strcmp(arg, "-saveonquit") == 0
                   || std::strcmp(arg, "-record") == 0 || std::strcmp(arg, "-replay") == 0
                   || std::strcmp(arg, "-mode") == 0
                   || std::strcmp(arg, "-newparS") == 0) {
            next(); // accepted CLI compatibility; interactive features not ported
        }
    }
    return 0;
}

int run_plk_common(const pham_host_v1* host,
                   const pham_dataset_v1* dataset,
                   const char* output_dir,
                   const char* plugin_name,
                   int default_yplot)
{
    (void)output_dir;
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    PlkOptions options;
    options.yplot = default_yplot;
    const int parsed = parse_plk_args(host, options, plugin_name);
    if (parsed == 1) {
        return 0;
    }
    if (parsed < 0) {
        return 2;
    }
    const bool prefit = options.yplot == 1;
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    phametron::ResidualPanel panel =
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   options.xplot,
                   pepoch,
                   prefit,
                   options.factor,
                   false);
    phametron::ResidualPlotOptions plot_options;
    plot_options.device = options.device;
    switch (options.xplot) {
    case 5:
        plot_options.x_label = "TOA number";
        break;
    case 7:
        plot_options.x_label = "Frequency (MHz)";
        break;
    case 10:
        plot_options.x_label = "Year";
        break;
    case 3:
    default:
        plot_options.x_label = "MJD - PEPOCH";
        break;
    }
    plot_options.y_label =
        std::string(prefit ? "Pre-fit residual (" : "Post-fit residual (")
        + options.unit_label + ")";
    plot_options.no_title = options.no_head;
    plot_options.title = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    plot_options.font_size = options.publish ? 1.8f : 1.2f;
    plot_options.error_bars = true;
    if (options.lockx) {
        plot_options.x_range_set = true;
        plot_options.x_min = options.lockx1;
        plot_options.x_max = options.lockx2;
    }
    if (options.locky) {
        plot_options.y_range_set = true;
        plot_options.y_min = options.locky1;
        plot_options.y_max = options.locky2;
    }
    std::vector<phametron::ResidualPanel> panels;
    panels.push_back(std::move(panel));
    if (!phametron::plot_multi_residuals(panels, plot_options)) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "plk/quickplot: failed to draw plot");
        }
        return 3;
    }
    return 0;
}

int run_plk(const pham_host_v1* host,
            const pham_dataset_v1* dataset,
            const char* output_dir)
{
    return run_plk_common(host, dataset, output_dir, "plk", 1);
}

int run_quickplot(const pham_host_v1* host,
                  const pham_dataset_v1* dataset,
                  const char* output_dir)
{
    return run_plk_common(host, dataset, output_dir, "quickplot", 2);
}

int run_splk(const pham_host_v1* host,
             const pham_dataset_v1* dataset,
             const char* output_dir)
{
    (void)output_dir;
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    SplkState& state = splk_state();
    if (host->batch_index == 0) {
        state.panels.clear();
        state.options = SplkOptions{};
    }
    const int argc = host->argc;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        auto next = [&]() -> const char* {
            if (i + 1 >= argc || host->argv[i + 1] == nullptr) {
                return nullptr;
            }
            return host->argv[++i];
        };
        if (std::strcmp(arg, "-f") == 0) {
            next();
            next();
        } else if (std::strcmp(arg, "-overlay") == 0) {
            state.options.overlay = true;
        } else if (std::strcmp(arg, "-g") == 0 || std::strcmp(arg, "-grdev") == 0) {
            if (const char* value = next()) {
                state.options.device = value;
            }
        } else if (std::strcmp(arg, "-dcm") == 0 || std::strcmp(arg, "-dcf") == 0) {
            next();
        }
    }
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    state.panels.push_back(
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   3,
                   pepoch,
                   false,
                   1.0e6,
                   true));
    const bool is_last =
        host->batch_count <= 1 || host->batch_index + 1 >= host->batch_count;
    if (!is_last) {
        return 0;
    }
    phametron::ResidualPlotOptions plot_options;
    plot_options.device = state.options.device;
    plot_options.x_label = "MJD - PEPOCH";
    plot_options.y_label = "Residual (microseconds)";
    plot_options.error_bars = true;
    const bool ok = phametron::plot_multi_residuals(state.panels, plot_options);
    state.panels.clear();
    if (!ok) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "splk: failed to draw plot");
        }
        return 2;
    }
    return 0;
}

const pham_plugin_v1 kPlotManyPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "plotMany",
    "1.0.0",
    "stacked residual plots for one or more pulsars (TEMPO2 plotMany, non-interactive "
    "subset)",
    run_plot_many,
    nullptr,
};

const pham_plugin_v1 kPlkPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "plk",
    "1.0.0",
    "residual plot (TEMPO2 plk, non-interactive PGPLOT subset)",
    run_plk,
    nullptr,
};

const pham_plugin_v1 kQuickplotPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "quickplot",
    "1.0.0",
    "residual plot (TEMPO2 quickplot, non-interactive PGPLOT subset)",
    run_quickplot,
    nullptr,
};

const pham_plugin_v1 kSplkPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "splk",
    "1.0.0",
    "stacked residual plots for multiple pulsars (TEMPO2 splk, non-interactive subset)",
    run_splk,
    nullptr,
};

} // namespace

const pham_plugin_v1& plot_many_descriptor() { return kPlotManyPlugin; }
const pham_plugin_v1& plk_descriptor() { return kPlkPlugin; }
const pham_plugin_v1& quickplot_descriptor() { return kQuickplotPlugin; }
const pham_plugin_v1& splk_descriptor() { return kSplkPlugin; }

} // namespace phametron::plugin_builtins
