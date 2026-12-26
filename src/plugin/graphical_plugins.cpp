// TEMPO2 graphical plugin ports (non-interactive PGPLOT subset):
//   - plotMany: stacked/overlaid residual panels for one or more pulsars
//   - plk / quickplot: residual plots with common TEMPO2 x/y axis codes
//     (pre/postfit residual, MJD-PEPOCH, orbital phase, TOA number, day of
//     year, frequency, TOA error, year, elevation, rounded MJD),
//     -ms/-us/-ns/-min/-period units, -grdev/-g, -lockx/-locky, -publish,
//     -nohead, and optional .res output (-outres PATH / -writeres)
//   - splk: stacked/overlaid postfit residual panels + optional .res output
// Interactive PGPLOT key/mouse menus of the reference plugins are not ported;
// plots are rendered once and closed.

#include "builtin_plugins.hpp"

#include "phametron/plot/plot.hpp"

#include <cpgplot.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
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
sat_at(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->sat_mjd != nullptr) {
        return static_cast<double>(extras->sat_mjd[i]);
    }
    return dataset->sat_mjd != nullptr ? dataset->sat_mjd[i] : 0.0;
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

// Civil-date helpers for TEMPO2 day-of-year / year plotting axes.
long days_from_civil(int year, int month, int day)
{
    year -= month <= 2 ? 1 : 0;
    const int era = (year >= 0 ? year : year - 399) / 400;
    const unsigned yoe = static_cast<unsigned>(year - era * 400);
    const unsigned doy =
        static_cast<unsigned>((153 * (month + (month > 2 ? -3 : 9)) + 2) / 5 + day - 1);
    const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + static_cast<long>(doe) - 719468;
}

double jan1_mjd(int year)
{
    return static_cast<double>(days_from_civil(year, 1, 1)) + 40587.0;
}

double mjd_to_year_fraction(double mjd)
{
    int year = static_cast<int>(std::floor(2000.0 + (mjd - 51544.5) / 365.25));
    while (mjd < jan1_mjd(year)) {
        --year;
    }
    while (mjd >= jan1_mjd(year + 1)) {
        ++year;
    }
    const double start = jan1_mjd(year);
    const double end = jan1_mjd(year + 1);
    return static_cast<double>(year) + (mjd - start) / (end - start);
}

double mjd_to_day_of_year(double mjd)
{
    int year = static_cast<int>(std::floor(2000.0 + (mjd - 51544.5) / 365.25));
    while (mjd < jan1_mjd(year)) {
        --year;
    }
    while (mjd >= jan1_mjd(year + 1)) {
        ++year;
    }
    return mjd - jan1_mjd(year) + 1.0;
}

double orbital_phase(const pham_host_v1* host, double bat)
{
    const double pb = param_value(host, "PB", 0.0);
    if (!(pb > 0.0)) {
        return 0.0;
    }
    const double t0 = param_value(host, "T0", 0.0);
    double phase = std::fmod((bat - t0) / pb, 1.0);
    if (phase < 0.0) {
        phase += 1.0;
    }
    return phase;
}

double elevation_deg(const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras == nullptr || extras->zenith == nullptr
        || extras->psr_position == nullptr) {
        return 0.0;
    }
    const double* z = extras->zenith + static_cast<std::size_t>(i) * 3;
    const double* p = extras->psr_position + static_cast<std::size_t>(i) * 3;
    const double zn = std::sqrt(z[0] * z[0] + z[1] * z[1] + z[2] * z[2]);
    const double pn = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    if (zn == 0.0 || pn == 0.0) {
        return 0.0;
    }
    double sin_el = (z[0] * p[0] + z[1] * p[1] + z[2] * p[2]) / (zn * pn);
    sin_el = std::max(-1.0, std::min(1.0, sin_el));
    return std::asin(sin_el) * 180.0 / M_PI;
}

// Axis code semantics (reference plk/quickplot setPlot):
//   1 prefit residual, 2 postfit residual, 3 MJD (BAT - centre), 4 orbital
//   phase, 5 TOA number, 6 day of year, 7 observing frequency, 8 TOA error
//   (us), 10 year, 11 elevation (deg), 12 rounded MJD.
double axis_value(const pham_dataset_v1* dataset,
                  const pham_toa_extras_v1* extras,
                  const pham_host_v1* host,
                  int code,
                  uint32_t i,
                  std::size_t seq,
                  double centre_mjd,
                  double factor)
{
    switch (code) {
    case 1:
        return residual_at(dataset, extras, i, true) * factor;
    case 2:
        return residual_at(dataset, extras, i, false) * factor;
    case 4:
        return orbital_phase(host, bat_at(dataset, extras, i));
    case 5:
        return static_cast<double>(seq + 1);
    case 6:
        return mjd_to_day_of_year(bat_at(dataset, extras, i));
    case 7:
        return freq_at(dataset, i);
    case 8:
        return error_at(dataset, extras, i) * 1.0e6;
    case 10:
        return mjd_to_year_fraction(bat_at(dataset, extras, i));
    case 11:
        return elevation_deg(extras, i);
    case 12:
        return std::round(sat_at(dataset, extras, i));
    case 3:
    default:
        return bat_at(dataset, extras, i) - centre_mjd;
    }
}

std::string axis_label(int code,
                       bool residual_y,
                       const std::string& unit_label,
                       const std::string& mjd_label)
{
    switch (code) {
    case 1:
        return residual_y ? "Pre-fit residual (" + unit_label + ")" : "Pre-fit residual";
    case 2:
        return residual_y ? "Post-fit residual (" + unit_label + ")"
                          : "Post-fit residual";
    case 4:
        return "Orbital phase";
    case 5:
        return "TOA number";
    case 6:
        return "Day of year";
    case 7:
        return "Frequency (MHz)";
    case 8:
        return "TOA error (us)";
    case 9:
        return "User value";
    case 10:
        return "Year";
    case 11:
        return "Elevation (deg)";
    case 12:
        return "Rounded MJD";
    case 3:
    default:
        return mjd_label;
    }
}

phametron::ResidualPanel make_panel(const pham_dataset_v1* dataset,
                                    const pham_host_v1* host,
                                    const std::string& label,
                                    int x_code,
                                    int y_code,
                                    double centre_mjd,
                                    double factor,
                                    bool remove_mean,
                                    bool with_errors)
{
    phametron::ResidualPanel panel;
    panel.label = label;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const uint32_t n = dataset->n_toas;
    const bool y_is_residual = y_code == 1 || y_code == 2;
    double mean = 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
            continue;
        }
        const std::size_t seq = panel.x.size();
        const double x =
            axis_value(dataset, extras, host, x_code, i, seq, centre_mjd, factor);
        const double y =
            axis_value(dataset, extras, host, y_code, i, seq, centre_mjd, factor);
        panel.x.push_back(x);
        panel.y.push_back(y);
        if (with_errors && y_is_residual) {
            panel.yerr.push_back(error_at(dataset, extras, i) * std::fabs(factor));
        }
        panel.freq_mhz.push_back(freq_at(dataset, i));
        mean += y;
    }
    if (remove_mean && y_is_residual && !panel.y.empty()) {
        mean /= static_cast<double>(panel.y.size());
        for (double& value : panel.y) {
            value -= mean;
        }
    }
    return panel;
}

std::string format_hms(double radians)
{
    double hours = radians * 12.0 / M_PI;
    hours = std::fmod(hours, 24.0);
    if (hours < 0.0) {
        hours += 24.0;
    }
    const int h = static_cast<int>(hours);
    const double minutes = (hours - h) * 60.0;
    const int m = static_cast<int>(minutes);
    const double seconds = (minutes - m) * 60.0;
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%02d:%02d:%09.6f", h, m, seconds);
    return buffer;
}

std::string format_dms(double radians)
{
    double degrees = radians * 180.0 / M_PI;
    const char sign = degrees < 0.0 ? '-' : '+';
    degrees = std::fabs(degrees);
    const int d = static_cast<int>(degrees);
    const double minutes = (degrees - d) * 60.0;
    const int m = static_cast<int>(minutes);
    const double seconds = (minutes - m) * 60.0;
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%c%02d:%02d:%09.6f", sign, d, m, seconds);
    return buffer;
}

std::string join_path(const std::string& dir, const std::string& filename)
{
    if (!filename.empty() && filename[0] == '/') {
        return filename;
    }
    const std::string base = dir.empty() ? std::string(".") : dir;
    std::string result = base;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename;
    return result;
}

// Write the reference `r`-key .res listing (splk_plug.C): header + BAT-PEPOCH,
// residual (s), error (s) for every observation.
bool write_res_file(const pham_dataset_v1* dataset,
                    const pham_host_v1* host,
                    const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return false;
    }
    const char* name = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    const double f0 = param_value(host, "F0", 0.0);
    const double raj = param_value(host, "RAJ", 0.0);
    const double decj = param_value(host, "DECJ", 0.0);
    std::fprintf(out, "#PSR %s\n", name);
    std::fprintf(out, "#F0  %.14Lf\n", static_cast<long double>(f0));
    std::fprintf(out, "#RAJ %s\n", format_hms(raj).c_str());
    std::fprintf(out, "#DECJ %s\n", format_dms(decj).c_str());
    const pham_toa_extras_v1* extras = extras_of(dataset);
    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const double bat = bat_at(dataset, extras, i);
        const double residual = residual_at(dataset, extras, i, false);
        const double error = error_at(dataset, extras, i);
        std::fprintf(out, "%.5lf %.5lg %.5lg\n", bat - pepoch, residual, error);
    }
    std::fclose(out);
    return true;
}

void write_requested_res(const pham_host_v1* host,
                         const pham_dataset_v1* dataset,
                         const std::string& output_dir,
                         const std::string& outres,
                         bool writeres)
{
    if (outres.empty() && !writeres) {
        return;
    }
    std::string path = outres;
    if (path.empty()) {
        const std::string name =
            dataset->pulsar_name != nullptr ? dataset->pulsar_name : "pulsar";
        path =
            join_path(output_dir.empty() ? std::string(".") : output_dir, name + ".res");
    }
    if (!write_res_file(dataset, host, path) && host != nullptr && host->log != nullptr) {
        host->log(host->log_user_data,
                  PHAM_PLUGIN_LOG_WARN,
                  "graphical plugin: failed to write .res file");
    }
}

struct ScriptEvent {
    char key = 0;
    bool has_cursor = false;
    double x = 0.0;
    double y = 0.0;
};

struct PlotManyOptions {
    std::string device = "/vps";
    double centre_mjd = 54500.0;
    float font_size = 1.2f;
    float point_size = 1.0f;
    int point_style = 16;
    bool plot_us = false;
    bool error_bars = true;
    bool reverse = false;
    int overlay = 0;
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
    bool interactive = false;
    std::string keys;
    std::string replay_file;
    std::string record_file;
    std::string outres;
    bool writeres = false;
};

struct SplkModelInfo {
    std::string name;
    double f0 = 0.0;
    double raj = 0.0;
    double decj = 0.0;
};

struct SplkState {
    std::vector<phametron::ResidualPanel> panels;
    std::vector<phametron::ResidualPanel> prefit_panels;
    std::vector<SplkModelInfo> models;
    SplkOptions options;
    bool show_prefit = false;
    bool autoscale_x = true;
    bool autoscale_y = true;
    float aspect = 0.618f;
    float font_size = 1.2f;
    double last_x1 = 0.0;
    double last_x2 = 1.0;
    double last_y1 = 0.0;
    double last_y2 = 1.0;
    bool have_ranges = false;
    std::vector<ScriptEvent> events;
    std::size_t event_index = 0;
    bool scripted = false;
};

SplkState& splk_state()
{
    static SplkState state;
    return state;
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
            if (const char* value = next()) {
                options.overlay = std::atoi(value);
            }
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
                        "[-noerror] [-overlay n]\n");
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
            next();
        }
    }

    const std::size_t model_index =
        host->batch_count > 1 ? static_cast<std::size_t>(host->batch_index) : 0;
    double factor = 1.0e6;
    if (!options.scales.empty() && model_index < options.scales.size()) {
        factor *= options.scales[model_index];
    }
    const bool use_year = options.centre_mjd == -1.0;
    state.panels.push_back(
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   use_year ? 10 : 3,
                   2,
                   options.centre_mjd,
                   factor,
                   true,
                   options.error_bars));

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
    plot_options.overlay = options.overlay > 0;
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
    bool writeres = false;
    bool interactive = false;
    std::string keys;
    std::string replay_file;
    std::string record_file;
    float lockx1 = 0.0f;
    float lockx2 = 0.0f;
    float locky1 = 0.0f;
    float locky2 = 0.0f;
    std::string outres;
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
        } else if (std::strcmp(arg, "-interactive") == 0) {
            options.interactive = true;
        } else if (std::strcmp(arg, "-keys") == 0) {
            if (const char* value = next()) {
                options.keys = value;
            }
        } else if (std::strcmp(arg, "-record") == 0) {
            if (const char* value = next()) {
                options.record_file = value;
            }
        } else if (std::strcmp(arg, "-replay") == 0) {
            if (const char* value = next()) {
                options.replay_file = value;
            }
        } else if (std::strcmp(arg, "-publish") == 0) {
            options.publish = true;
        } else if (std::strcmp(arg, "-image") == 0) {
            options.publish = true;
        } else if (std::strcmp(arg, "-nohead") == 0) {
            options.no_head = true;
        } else if (std::strcmp(arg, "-reswrite") == 0) {
            options.writeres = true;
        } else if (std::strcmp(arg, "-outres") == 0
                   || std::strcmp(arg, "-resfile") == 0) {
            if (const char* value = next()) {
                options.outres = value;
            }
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
                        "[-lockx a b] [-locky a b] [-outres path|-reswrite] "
                        "[-interactive] [-keys seq] [-record file] [-replay file]\n",
                        plugin_name);
            return 1;
        } else if (std::strcmp(arg, "-menu") == 0 || std::strcmp(arg, "-setup") == 0
                   || std::strcmp(arg, "-bands") == 0 || std::strcmp(arg, "-colour") == 0
                   || std::strcmp(arg, "-saveonquit") == 0
                   || std::strcmp(arg, "-mode") == 0
                   || std::strcmp(arg, "-newparS") == 0) {
            next();
        }
    }
    return 0;
}

bool device_is_interactive(const std::string& device)
{
    if (device == "?") {
        return true;
    }
    std::string type = device;
    const std::size_t slash = device.rfind('/');
    if (slash != std::string::npos) {
        type = device.substr(slash + 1);
    }
    for (char& c : type) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return type == "xs" || type == "xwindow" || type == "xserve" || type == "sdl"
           || type == "wg" || type == "x11" || type == "xterm";
}

void prepare_interactive_device_env(const std::string& device)
{
#if !defined(_WIN32)
    std::string lower = device;
    const std::size_t slash = lower.rfind('/');
    if (slash != std::string::npos) {
        lower = lower.substr(slash + 1);
    }
    for (char& c : lower) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    // The interactive loop closes the device when the user presses q; for
    // /SDL don't additionally hold the final frame waiting for Esc/Q/close
    // unless the user explicitly set PGPLOT_SDL_HOLD.
    if (lower == "sdl" && std::getenv("PGPLOT_SDL_HOLD") == nullptr) {
        setenv("PGPLOT_SDL_HOLD", "0", 0);
    }
#endif
}

std::vector<ScriptEvent> parse_keys_script(const std::string& keys)
{
    std::vector<ScriptEvent> events;
    for (char c : keys) {
        if (c == '\n' || c == '\r' || c == ' ') {
            continue;
        }
        events.push_back({ c, false, 0.0, 0.0 });
    }
    return events;
}

bool load_replay_events(const std::string& path, std::vector<ScriptEvent>& events)
{
    std::ifstream in(path);
    if (!in) {
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#') {
            continue;
        }
        std::istringstream stream(line.substr(first));
        std::string kind;
        stream >> kind;
        if (kind == "key") {
            int code = 0;
            if (stream >> code) {
                events.push_back({ static_cast<char>(code & 0xff), false, 0.0, 0.0 });
            }
        } else if (kind == "mouse") {
            double x = 0.0;
            double y = 0.0;
            int code = 0;
            if (stream >> x >> y >> code) {
                events.push_back({ static_cast<char>(code & 0xff), true, x, y });
            }
        } else {
            for (char c : line.substr(first)) {
                if (!std::isspace(static_cast<unsigned char>(c))) {
                    events.push_back({ c, false, 0.0, 0.0 });
                }
            }
        }
    }
    return true;
}

void write_script_event(std::FILE* record, const ScriptEvent& event)
{
    if (record == nullptr) {
        return;
    }
    if (event.has_cursor) {
        std::fprintf(record,
                     "mouse %.12g %.12g %d\n",
                     event.x,
                     event.y,
                     static_cast<int>(static_cast<unsigned char>(event.key)));
    } else {
        std::fprintf(record,
                     "key %d\n",
                     static_cast<int>(static_cast<unsigned char>(event.key)));
    }
    std::fflush(record);
}

bool prompt_line(const char* prompt, std::string& out)
{
    std::printf("%s", prompt);
    std::fflush(stdout);
    char buffer[1024];
    if (std::fgets(buffer, sizeof(buffer), stdin) == nullptr) {
        return false;
    }
    out = buffer;
    while (!out.empty()
           && (out.back() == '\n' || out.back() == '\r' || out.back() == ' '
               || out.back() == '\t')) {
        out.pop_back();
    }
    return true;
}

struct InteractivePanelData {
    phametron::ResidualPanel panel;
    std::vector<uint32_t> ids;
    std::vector<char> deleted;
};

struct InteractivePlkState {
    int xplot = 3;
    int yplot = 2;
    double factor = 1.0;
    std::string unit_label = "seconds";
    bool remove_mean = false;
    bool show_errors = true;
    bool show_deleted = false;
    bool weighted = false;
    bool zoom_x = false;
    bool zoom_y = false;
    double zx1 = 0.0;
    double zx2 = 0.0;
    double zy1 = 0.0;
    double zy2 = 0.0;
    std::vector<int32_t> deleted; // local deleted mask (1 = deleted)
    double plotx1 = 0.0;
    double plotx2 = 1.0;
    double ploty1 = 0.0;
    double ploty2 = 1.0;
    double mouse_x = 0.0;
    double mouse_y = 0.0;
    bool have_cursor = false;
    bool no_head = false;
    bool publish = false;
    float font_size = 1.2f;
    float point_size = 1.0f;
    int point_style = 17;
    std::vector<ScriptEvent> events;
    std::size_t event_index = 0;
    bool scripted = false;
    std::string device;
    std::string pulsar_name;
};

InteractivePanelData build_interactive_panel(const pham_dataset_v1* dataset,
                                             const pham_host_v1* host,
                                             const InteractivePlkState& state)
{
    InteractivePanelData data;
    data.panel.label = state.pulsar_name;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    const bool y_is_residual = state.yplot == 1 || state.yplot == 2;
    double mean = 0.0;
    int active_count = 0;
    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const bool is_deleted = i < state.deleted.size() && state.deleted[i] != 0;
        if (is_deleted && !state.show_deleted) {
            continue;
        }
        const std::size_t seq = data.panel.x.size();
        const double x =
            axis_value(dataset, extras, host, state.xplot, i, seq, pepoch, state.factor);
        double y =
            axis_value(dataset, extras, host, state.yplot, i, seq, pepoch, state.factor);
        if (y_is_residual && state.remove_mean && !is_deleted) {
            mean += y;
            ++active_count;
        }
        data.panel.x.push_back(x);
        data.panel.y.push_back(y);
        if (state.show_errors && y_is_residual) {
            data.panel.yerr.push_back(error_at(dataset, extras, i)
                                      * std::fabs(state.factor));
        }
        data.panel.freq_mhz.push_back(freq_at(dataset, i));
        data.ids.push_back(i);
        data.deleted.push_back(is_deleted ? 1 : 0);
    }
    if (y_is_residual && state.remove_mean && active_count > 0) {
        mean /= static_cast<double>(active_count);
        for (std::size_t i = 0; i < data.panel.y.size(); ++i) {
            if (data.deleted[i] == 0) {
                data.panel.y[i] -= mean;
            }
        }
    }
    return data;
}

void draw_interactive_plk(const pham_dataset_v1* dataset,
                          const pham_host_v1* host,
                          const InteractivePlkState& state,
                          InteractivePanelData& data)
{
    data = build_interactive_panel(dataset, host, state);
    phametron::ResidualPanel& panel = data.panel;
    double xmin = 0.0;
    double xmax = 1.0;
    double ymin = 0.0;
    double ymax = 1.0;
    bool have_x = false;
    bool have_y = false;
    if (state.zoom_x) {
        xmin = state.zx1;
        xmax = state.zx2;
    } else {
        for (double x : panel.x) {
            if (!have_x) {
                xmin = xmax = x;
                have_x = true;
            } else {
                xmin = std::min(xmin, x);
                xmax = std::max(xmax, x);
            }
        }
    }
    if (xmax <= xmin) {
        xmin -= 0.5;
        xmax += 0.5;
    }
    if (state.zoom_y) {
        ymin = state.zy1;
        ymax = state.zy2;
    } else {
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            if (!state.zoom_x || (panel.x[i] >= xmin && panel.x[i] <= xmax)) {
                double lo = panel.y[i];
                double hi = panel.y[i];
                if (panel.yerr.size() == panel.y.size()) {
                    lo -= panel.yerr[i];
                    hi += panel.yerr[i];
                }
                if (!have_y) {
                    ymin = lo;
                    ymax = hi;
                    have_y = true;
                } else {
                    ymin = std::min(ymin, lo);
                    ymax = std::max(ymax, hi);
                }
            }
        }
        if (!have_y) {
            for (std::size_t i = 0; i < panel.y.size(); ++i) {
                if (!have_y) {
                    ymin = ymax = panel.y[i];
                    have_y = true;
                } else {
                    ymin = std::min(ymin, panel.y[i]);
                    ymax = std::max(ymax, panel.y[i]);
                }
            }
        }
    }
    if (ymax <= ymin) {
        ymin -= 0.5;
        ymax += 0.5;
    }
    if (!state.zoom_x) {
        const double pad = 0.05 * (xmax - xmin);
        xmin -= pad;
        xmax += pad;
    }
    if (!state.zoom_y) {
        const double pad = 0.10 * (ymax - ymin);
        ymin -= pad;
        ymax += pad;
    }

    cpgeras();
    cpgsci(1);
    cpgsls(1);
    // Menu/help lines at the top.
    cpgsvp(0.0, 1.0, 0.83, 1.0);
    cpgswin(0.0, 1.0, 0.0, 1.0);
    cpgsch(state.publish ? 1.3f : 0.65f);
    cpgsci(1);
    cpgtext(0.01,
            0.75,
            "q quit  h help  x fit  z zoom  u unzoom  d/X delete  i/A info  "
            "p par  c fitflag  w weighted  e errscale  P par  S tim  n withpn  "
            ": undelete  ; showdel  l list  E errors  M mean");
    cpgtext(0.01,
            0.35,
            "Axes: 1/2 pre/post  5/6 serial  7/8 day  9/a freq  !/@ err  "
            "%/^ year  &/* elev  (/ ) MJD  . post-x");
    cpgsch(state.font_size);

    const double left = 0.12;
    const double right = 0.84;
    const double bottom = 0.14;
    const double top = 0.80;
    cpgsvp(left, right, bottom, top);
    cpgswin(xmin, xmax, ymin, ymax);
    cpgsci(1);
    cpgsls(1);
    cpgbox("BCNST", 0.0, 0, "BCNST", 0.0, 0);
    const std::string xlabel =
        axis_label(state.xplot, false, state.unit_label, "MJD - PEPOCH");
    const std::string ylabel =
        axis_label(state.yplot, true, state.unit_label, "MJD - PEPOCH");
    cpglab(xlabel.c_str(), ylabel.c_str(), "");

    // Error bars first (active points only; deleted highlighted separately).
    if (state.show_errors && panel.yerr.size() == panel.x.size()) {
        std::vector<float> ex;
        std::vector<float> ey1;
        std::vector<float> ey2;
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            if (data.deleted[i] != 0) {
                continue;
            }
            ex.push_back(static_cast<float>(panel.x[i]));
            ey1.push_back(static_cast<float>(panel.y[i] - panel.yerr[i]));
            ey2.push_back(static_cast<float>(panel.y[i] + panel.yerr[i]));
        }
        cpgsci(1);
        if (!ex.empty()) {
            cpgerry(static_cast<int>(ex.size()), ex.data(), ey1.data(), ey2.data(), 1);
        }
    }

    const bool use_bands =
        panel.freq_mhz.size() == panel.x.size() && !panel.freq_mhz.empty();
    for (int colour = 0; colour < (use_bands ? 5 : 1); ++colour) {
        std::vector<float> px;
        std::vector<float> py;
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            if (data.deleted[i] != 0) {
                continue;
            }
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
        }
        if (px.empty()) {
            continue;
        }
        cpgsci(use_bands ? colour + 1 : 2);
        cpgsch(state.point_size);
        cpgpt(static_cast<int>(px.size()), px.data(), py.data(), state.point_style);
        cpgsch(state.font_size);
    }
    if (state.show_deleted) {
        std::vector<float> dx;
        std::vector<float> dy;
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            if (data.deleted[i] != 0) {
                dx.push_back(static_cast<float>(panel.x[i]));
                dy.push_back(static_cast<float>(panel.y[i]));
            }
        }
        if (!dx.empty()) {
            cpgsci(8);
            cpgpt(static_cast<int>(dx.size()), dx.data(), dy.data(), 0);
        }
    }
    cpgsci(1);

    // Right label and status line.
    cpgsvp(right + 0.01, 0.99, bottom, top);
    cpgswin(0.0, 1.0, 0.0, 1.0);
    cpgsch(1.0);
    cpgtext(0.0, 0.5, state.pulsar_name.c_str());
    cpgsvp(0.0, 1.0, 0.0, 0.12);
    cpgswin(0.0, 1.0, 0.0, 1.0);
    cpgsch(0.65f);
    const double mean_y = [&panel]() {
        double sum = 0.0;
        for (double v : panel.y) {
            sum += v;
        }
        return panel.y.empty() ? 0.0 : sum / static_cast<double>(panel.y.size());
    }();
    char status[512];
    std::snprintf(status,
                  sizeof(status),
                  "PSR %s  n=%zu  x=%s  y=%s  mean=%.5g  zoom=%s%s  weighted=%s  "
                  "errors=%s  showDeleted=%s",
                  state.pulsar_name.c_str(),
                  panel.x.size(),
                  xlabel.c_str(),
                  ylabel.c_str(),
                  mean_y,
                  state.zoom_x ? "x" : "-",
                  state.zoom_y ? "y" : "-",
                  state.weighted ? "on" : "off",
                  state.show_errors ? "on" : "off",
                  state.show_deleted ? "on" : "off");
    cpgsci(1);
    cpgtext(0.01, 0.35, status);
    // Reset world window to the plot area for cursor input.
    cpgsvp(left, right, bottom, top);
    cpgswin(xmin, xmax, ymin, ymax);
    // Keep the computed ranges available to the caller via mutable copy.
    (void)state;
}

int nearest_displayed_point(const InteractivePanelData& data,
                            const InteractivePlkState& state)
{
    if (data.panel.x.empty()) {
        return -1;
    }
    float vx1 = 0.0f;
    float vx2 = 0.0f;
    float vy1 = 0.0f;
    float vy2 = 0.0f;
    float wx1 = 0.0f;
    float wx2 = 0.0f;
    float wy1 = 0.0f;
    float wy2 = 0.0f;
    cpgqvp(3, &vx1, &vx2, &vy1, &vy2);
    cpgqwin(&wx1, &wx2, &wy1, &wy2);
    if (wx2 == wx1 || wy2 == wy1) {
        return -1;
    }
    const double xscale = static_cast<double>(vx2 - vx1) / (wx2 - wx1);
    const double yscale = static_cast<double>(vy2 - vy1) / (wy2 - wy1);
    const double mx = (state.mouse_x - wx1) * xscale;
    const double my = (state.mouse_y - wy1) * yscale;
    int best = -1;
    double best_distance = 0.0;
    for (std::size_t i = 0; i < data.panel.x.size(); ++i) {
        const double xpos = (data.panel.x[i] - wx1) * xscale;
        const double ypos = (data.panel.y[i] - wy1) * yscale;
        const double dist = (xpos - mx) * (xpos - mx) + (ypos - my) * (ypos - my);
        if (best == -1 || dist < best_distance) {
            best = static_cast<int>(i);
            best_distance = dist;
        }
    }
    return best;
}

void print_plk_interactive_help()
{
    std::printf(
        "Interactive plk/quickplot keys:\n"
        "  q quit                         h help\n"
        "  1/2 pre/post residual vs date  5/6 serial  7/8 day-of-year\n"
        "  9/a frequency  !/@ TOA error   %%/^ year  &/* elevation  (/ ) rounded MJD\n"
        "  . post-fit x-axis              E toggle error bars  M toggle mean removal\n"
        "  d/X or right mouse: delete/undelete nearest point (local mask)\n"
        "  i/A or left mouse:  identify nearest point\n"
        "  x refit (zoom range restricts rows when active)  z mouse zoom  u unzoom\n"
        "  s/f set zoom bounds  y clear y zoom  Y set y range (min max)\n"
        "  p change parameter value       c toggle parameter fit flag\n"
        "  w toggle weighted fit          e multiply TOA errors\n"
        "  P write new.par                Ctrl-W overwrite source par\n"
        "  S save new .tim                Ctrl-S overwrite source tim\n"
        "  n write withpn.tim             : undelete all  ; show/hide deleted\n"
        "  l list visible points          r reset view/local deleted mask\n"
        "  -keys seq / -replay file drive the same keys headlessly (for tests)\n");
}

bool apply_axis_key(InteractivePlkState& state, char key)
{
    switch (key) {
    case '1':
        state.xplot = 3;
        state.yplot = 1;
        return true;
    case '2':
        state.xplot = 3;
        state.yplot = 2;
        return true;
    case '5':
        state.xplot = 5;
        state.yplot = 1;
        return true;
    case '6':
        state.xplot = 5;
        state.yplot = 2;
        return true;
    case '7':
        state.xplot = 6;
        state.yplot = 1;
        return true;
    case '8':
        state.xplot = 6;
        state.yplot = 2;
        return true;
    case '9':
        state.xplot = 7;
        state.yplot = 1;
        return true;
    case 'a':
        state.xplot = 7;
        state.yplot = 2;
        return true;
    case '!':
        state.xplot = 8;
        state.yplot = 1;
        return true;
    case '@':
        state.xplot = 8;
        state.yplot = 2;
        return true;
    case '#':
        state.xplot = 9;
        state.yplot = 1;
        return true;
    case '$':
        state.xplot = 9;
        state.yplot = 2;
        return true;
    case '%':
        state.xplot = 10;
        state.yplot = 1;
        return true;
    case '^':
        state.xplot = 10;
        state.yplot = 2;
        return true;
    case '&':
        state.xplot = 11;
        state.yplot = 1;
        return true;
    case '*':
        state.xplot = 11;
        state.yplot = 2;
        return true;
    case '(':
        state.xplot = 12;
        state.yplot = 1;
        return true;
    case ')':
        state.xplot = 12;
        state.yplot = 2;
        return true;
    case '.':
        state.xplot = 2;
        return true;
    default:
        return false;
    }
}

int run_interactive_plk(const pham_host_v1* host,
                        const pham_dataset_v1* dataset,
                        const PlkOptions& options,
                        int default_yplot)
{
    (void)default_yplot;
    InteractivePlkState state;
    state.xplot = options.xplot;
    state.yplot = options.yplot;
    state.factor = options.factor;
    state.unit_label = options.unit_label;
    state.no_head = options.no_head;
    state.publish = options.publish;
    state.device = options.device;
    state.pulsar_name = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    state.deleted.assign(dataset->n_toas, 0);
    if (dataset->deleted != nullptr) {
        for (uint32_t i = 0; i < dataset->n_toas; ++i) {
            state.deleted[i] = dataset->deleted[i];
        }
    }
    if (!options.keys.empty()) {
        state.events = parse_keys_script(options.keys);
        state.scripted = true;
    } else if (!options.replay_file.empty()) {
        if (!load_replay_events(options.replay_file, state.events)) {
            if (host->log != nullptr) {
                host->log(host->log_user_data,
                          PHAM_PLUGIN_LOG_ERROR,
                          "plk/quickplot: cannot open replay file");
            }
            return 2;
        }
        state.scripted = true;
    }
    std::FILE* record = nullptr;
    if (!options.record_file.empty()) {
        record = std::fopen(options.record_file.c_str(), "w");
    }
    prepare_interactive_device_env(options.device);
    if (cpgbeg(0, options.device.c_str(), 1, 1) != 1) {
        if (record != nullptr) {
            std::fclose(record);
        }
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "plk/quickplot: cannot open PGPLOT device");
        }
        return 3;
    }
    cpgsch(options.publish ? 1.8f : 1.2f);
    cpgslw(2);
    cpgscf(2);
    cpgask(0);
    state.font_size = options.publish ? 1.8f : 1.2f;

    bool quit = false;
    bool need_draw = true;
    InteractivePanelData data;
    while (!quit) {
        if (need_draw) {
            draw_interactive_plk(dataset, host, state, data);
            need_draw = false;
        }
        ScriptEvent event;
        if (state.scripted) {
            if (state.event_index >= state.events.size()) {
                break;
            }
            event = state.events[state.event_index++];
            if (event.has_cursor) {
                state.mouse_x = event.x;
                state.mouse_y = event.y;
                state.have_cursor = true;
            }
        } else {
            float mx = 0.0f;
            float my = 0.0f;
            int status = cpgcurs(&mx, &my, &event.key);
            if (status != 1 && event.key == '\0') {
                break;
            }
            if (event.key == '\0') {
                continue;
            }
            state.mouse_x = static_cast<double>(mx);
            state.mouse_y = static_cast<double>(my);
            state.have_cursor = true;
            event.has_cursor = true;
            event.x = mx;
            event.y = my;
        }
        write_script_event(record, event);
        const char key = event.key;
        if (key == 'q') {
            quit = true;
            continue;
        }
        if (key == 'h' || key == '?') {
            print_plk_interactive_help();
            continue;
        }
        if (apply_axis_key(state, key)) {
            state.zoom_x = false;
            state.zoom_y = false;
            need_draw = true;
            continue;
        }
        if (key == 'E') {
            state.show_errors = !state.show_errors;
            need_draw = true;
            continue;
        }
        if (key == 'M') {
            state.remove_mean = !state.remove_mean;
            need_draw = true;
            continue;
        }
        if (key == ';') {
            state.show_deleted = !state.show_deleted;
            need_draw = true;
            continue;
        }
        if (key == ':') {
            std::printf("Undelete all\n");
            std::fill(state.deleted.begin(), state.deleted.end(), 0);
            need_draw = true;
            continue;
        }
        if (key == 'u') {
            state.zoom_x = false;
            state.zoom_y = false;
            need_draw = true;
            continue;
        }
        if (key == 'y') {
            state.zoom_y = false;
            need_draw = true;
            continue;
        }
        if (key == 'Y') {
            std::string lo;
            std::string hi;
            if (prompt_line("Enter y-range: minimum maximum ", lo)) {
                std::istringstream stream(lo);
                double a = 0.0;
                double b = 0.0;
                if (stream >> a >> b) {
                    state.zy1 = a;
                    state.zy2 = b;
                    state.zoom_y = true;
                    need_draw = true;
                }
            } else {
                (void)hi;
            }
            continue;
        }
        if (key == 'z') {
            if (state.have_cursor) {
                float mx = static_cast<float>(state.mouse_x);
                float my = static_cast<float>(state.mouse_y);
                float mx2 = 0.0f;
                float my2 = 0.0f;
                char key2 = 0;
                cpgband(2, 0, mx, my, &mx2, &my2, &key2);
                state.zx1 = std::min(static_cast<double>(mx), static_cast<double>(mx2));
                state.zx2 = std::max(static_cast<double>(mx), static_cast<double>(mx2));
                state.zy1 = std::min(static_cast<double>(my), static_cast<double>(my2));
                state.zy2 = std::max(static_cast<double>(my), static_cast<double>(my2));
                state.zoom_x = state.zx2 > state.zx1;
                state.zoom_y = state.zy2 > state.zy1;
                need_draw = true;
            }
            continue;
        }
        if (key == 's' || key == 'f') {
            if (state.have_cursor) {
                if (key == 's') {
                    state.zx1 = state.mouse_x;
                    state.zx2 = state.mouse_x;
                    state.zoom_x = true;
                } else if (state.zoom_x) {
                    state.zx2 = state.mouse_x;
                    if (state.zx2 < state.zx1) {
                        std::swap(state.zx1, state.zx2);
                    }
                    state.zoom_y = false;
                    need_draw = true;
                }
            }
            continue;
        }
        if (key == 'd' || key == 'X') {
            if (state.have_cursor) {
                const int index = nearest_displayed_point(data, state);
                if (index >= 0) {
                    const uint32_t id = data.ids[static_cast<std::size_t>(index)];
                    if (id < state.deleted.size()) {
                        state.deleted[id] = state.deleted[id] ? 0 : 1;
                        need_draw = true;
                    }
                }
            }
            continue;
        }
        if (key == 'i' || key == 'A') {
            if (state.have_cursor) {
                const int index = nearest_displayed_point(data, state);
                if (index >= 0) {
                    const uint32_t id = data.ids[static_cast<std::size_t>(index)];
                    const pham_toa_extras_v1* extras = extras_of(dataset);
                    std::printf("Closest point has TOA number %u (starting from 1)\n",
                                id + 1);
                    std::printf("SAT = %.14Lf, TOA error = %.3f (us)\n",
                                static_cast<long double>(sat_at(dataset, extras, id)),
                                error_at(dataset, extras, id) * 1.0e6);
                    std::printf("BAT = %.14Lf\n",
                                static_cast<long double>(bat_at(dataset, extras, id)));
                    std::printf("Pre-fit residual = %g\n",
                                residual_at(dataset, extras, id, true));
                    std::printf("Post-fit residual = %g\n",
                                residual_at(dataset, extras, id, false));
                    std::printf("Observing frequency = %f\n", freq_at(dataset, id));
                    std::printf("deleted = %s\n", state.deleted[id] ? "yes" : "no");
                }
            }
            continue;
        }
        if (key == 'x') {
            std::vector<int32_t> mask = state.deleted;
            if (state.zoom_x) {
                const pham_toa_extras_v1* extras = extras_of(dataset);
                const double pepoch = param_value(host, "PEPOCH", 0.0);
                for (uint32_t i = 0; i < dataset->n_toas; ++i) {
                    if (mask[i] != 0) {
                        continue;
                    }
                    const double x = axis_value(dataset,
                                                extras,
                                                host,
                                                state.xplot,
                                                i,
                                                i,
                                                pepoch,
                                                state.factor);
                    if (x < state.zx1 || x > state.zx2) {
                        mask[i] = 1;
                    }
                }
            }
            if (host->refit != nullptr
                && host->refit(host->refit_user_data,
                               mask.empty() ? nullptr : mask.data(),
                               dataset->n_toas)
                       != 0) {
                std::printf("Refit completed\n");
                state.zoom_y = false;
                need_draw = true;
            } else {
                std::printf("Refit failed\n");
            }
            continue;
        }
        if (key == 'p') {
            std::string pname;
            if (prompt_line("Enter name of parameter to change: ", pname)
                && !pname.empty()) {
                pham_parameter_v1 parameter{};
                if (host->get_parameter != nullptr
                    && host->get_parameter(host->parameter_user_data,
                                           pname.c_str(),
                                           &parameter)
                           != 0) {
                    std::printf("%s = %.14Lg\n", pname.c_str(), parameter.value);
                }
                std::string pval;
                if (prompt_line("Change to: ", pval) && !pval.empty()) {
                    const double value = std::strtod(pval.c_str(), nullptr);
                    if (host->set_parameter_value != nullptr
                        && host->set_parameter_value(host->parameter_value_user_data,
                                                     pname.c_str(),
                                                     value)
                               != 0) {
                        if (host->recompute_residuals != nullptr) {
                            host->recompute_residuals(
                                host->recompute_user_data,
                                state.deleted.empty() ? nullptr : state.deleted.data(),
                                dataset->n_toas);
                        }
                        need_draw = true;
                    } else {
                        std::printf("Unknown parameter or cannot change\n");
                    }
                }
            }
            continue;
        }
        if (key == 'c') {
            std::string pname;
            if (prompt_line("Enter parameter name to toggle fitting (empty for list): ",
                            pname)) {
                if (pname.empty()) {
                    std::printf("Use -list / session parameters to inspect names\n");
                } else {
                    pham_parameter_v1 parameter{};
                    const bool exists = host->get_parameter != nullptr
                                        && host->get_parameter(host->parameter_user_data,
                                                               pname.c_str(),
                                                               &parameter)
                                               != 0;
                    const bool currently_fitted =
                        exists && (parameter.fit_flag == 1 || parameter.fit_flag == 2);
                    const bool fitted = !currently_fitted;
                    if (host->set_parameter_fitted != nullptr
                        && host->set_parameter_fitted(host->parameter_fitted_user_data,
                                                      pname.c_str(),
                                                      fitted ? 1 : 0)
                               != 0) {
                        std::printf("%s fitting %s\n",
                                    pname.c_str(),
                                    fitted ? "on" : "off");
                    } else {
                        std::printf("Cannot set fit flag for %s\n", pname.c_str());
                    }
                }
            }
            continue;
        }
        if (key == 'w') {
            state.weighted = !state.weighted;
            if (host->set_weighted_fit != nullptr) {
                host->set_weighted_fit(host->weighted_fit_user_data,
                                       state.weighted ? 1 : 0);
            }
            std::printf("Weighted fit %s\n", state.weighted ? "on" : "off");
            continue;
        }
        if (key == 'e') {
            std::string value;
            if (prompt_line("Enter error multiplication factor: ", value)) {
                const double factor = std::strtod(value.c_str(), nullptr);
                if (factor > 0.0 && host->scale_toa_errors != nullptr
                    && host->scale_toa_errors(host->error_scale_user_data, factor) != 0) {
                    need_draw = true;
                }
            }
            continue;
        }
        if (key == 'P') {
            if (host->write_par != nullptr
                && host->write_par(host->par_writer_user_data, "new.par") != 0) {
                std::printf("Wrote new.par\n");
            } else {
                std::printf("Failed to write new.par\n");
            }
            continue;
        }
        if (key == 23) { // Ctrl-W: overwrite source par
            const char* par_path = nullptr;
            const char* tim_path = nullptr;
            if (host->get_source_paths != nullptr) {
                host->get_source_paths(host->source_paths_user_data,
                                       &par_path,
                                       &tim_path);
            }
            (void)tim_path;
            if (par_path != nullptr && host->write_par != nullptr
                && host->write_par(host->par_writer_user_data, par_path) != 0) {
                std::printf("Overwrote %s\n", par_path);
            } else {
                std::printf("No source par path to overwrite\n");
            }
            continue;
        }
        if (key == 'S') {
            std::string format;
            std::string filename;
            if (!prompt_line("Enter format (tempo2/parkes): ", format)) {
                format = "tempo2";
            }
            if (!prompt_line("New .tim file name: ", filename) || filename.empty()) {
                filename = "new.tim";
            }
            if (host->write_tim_edited != nullptr
                && host->write_tim_edited(host->tim_edited_user_data,
                                          filename.c_str(),
                                          state.deleted.empty() ? nullptr
                                                                : state.deleted.data(),
                                          dataset->n_toas,
                                          nullptr,
                                          0,
                                          nullptr,
                                          0)
                       != 0) {
                std::printf("Wrote %s\n", filename.c_str());
            } else {
                std::printf("Failed to write %s\n", filename.c_str());
            }
            continue;
        }
        if (key == 19) { // Ctrl-S: overwrite source tim
            const char* par_path = nullptr;
            const char* tim_path = nullptr;
            if (host->get_source_paths != nullptr) {
                host->get_source_paths(host->source_paths_user_data,
                                       &par_path,
                                       &tim_path);
            }
            (void)par_path;
            if (tim_path != nullptr && host->write_tim_edited != nullptr
                && host->write_tim_edited(host->tim_edited_user_data,
                                          tim_path,
                                          state.deleted.empty() ? nullptr
                                                                : state.deleted.data(),
                                          dataset->n_toas,
                                          nullptr,
                                          0,
                                          nullptr,
                                          0)
                       != 0) {
                std::printf("Overwrote %s\n", tim_path);
            } else {
                std::printf("No source tim path to overwrite\n");
            }
            continue;
        }
        if (key == 'n') {
            const pham_toa_extras_v1* extras = extras_of(dataset);
            if (extras != nullptr && extras->pulse_number != nullptr
                && host->write_tim_edited != nullptr) {
                std::vector<std::string> values_str(dataset->n_toas);
                std::vector<const char*> values(dataset->n_toas);
                const int64_t base = extras->pulse_number[0];
                for (uint32_t i = 0; i < dataset->n_toas; ++i) {
                    values_str[i] = std::to_string(extras->pulse_number[i] - base);
                    values[i] = values_str[i].c_str();
                }
                pham_tim_flag_edit_v1 edits[2]{};
                edits[0].struct_size =
                    static_cast<uint32_t>(sizeof(pham_tim_flag_edit_v1));
                edits[0].remove_existing = 1;
                edits[0].flag_name = "-pnadd";
                edits[0].values = nullptr;
                edits[1].struct_size =
                    static_cast<uint32_t>(sizeof(pham_tim_flag_edit_v1));
                edits[1].remove_existing = 0;
                edits[1].flag_name = "-pn";
                edits[1].values = values.data();
                if (host->write_tim_edited(host->tim_edited_user_data,
                                           "withpn.tim",
                                           state.deleted.empty() ? nullptr
                                                                 : state.deleted.data(),
                                           dataset->n_toas,
                                           edits,
                                           2,
                                           nullptr,
                                           0)
                    != 0) {
                    std::printf("Wrote withpn.tim\n");
                }
            } else {
                std::printf("Pulse numbers unavailable\n");
            }
            continue;
        }
        if (key == 'l') {
            const pham_toa_extras_v1* extras = extras_of(dataset);
            const double pepoch = param_value(host, "PEPOCH", 0.0);
            for (std::size_t k = 0; k < data.panel.x.size(); ++k) {
                const uint32_t id = data.ids[k];
                if (state.zoom_x
                    && (data.panel.x[k] < state.zx1 || data.panel.x[k] > state.zx2)) {
                    continue;
                }
                std::printf("%u %.14Lf %.8g %.8g %.8g %.8g %s\n",
                            id + 1,
                            static_cast<long double>(sat_at(dataset, extras, id)),
                            data.panel.x[k],
                            data.panel.y[k],
                            error_at(dataset, extras, id) * 1.0e6,
                            freq_at(dataset, id),
                            (data.deleted[k] ? "deleted" : "active"));
            }
            (void)pepoch;
            continue;
        }
        if (key == 'r') {
            if (dataset->deleted != nullptr) {
                for (uint32_t i = 0; i < dataset->n_toas; ++i) {
                    state.deleted[i] = dataset->deleted[i];
                }
            }
            state.zoom_x = false;
            state.zoom_y = false;
            state.show_errors = true;
            state.remove_mean = false;
            need_draw = true;
            continue;
        }
        std::printf("Unknown key press %c\n", key);
    }
    if (record != nullptr) {
        std::fclose(record);
    }
    cpgend();
    return 0;
}

int run_plk_common(const pham_host_v1* host,
                   const pham_dataset_v1* dataset,
                   const char* output_dir,
                   const char* plugin_name,
                   int default_yplot)
{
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
    write_requested_res(host,
                        dataset,
                        output_dir != nullptr ? output_dir : ".",
                        options.outres,
                        options.writeres);
    const bool interactive = options.interactive || !options.keys.empty()
                             || !options.replay_file.empty()
                             || device_is_interactive(options.device);
    if (interactive) {
        return run_interactive_plk(host, dataset, options, default_yplot);
    }
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    phametron::ResidualPanel panel =
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   options.xplot,
                   options.yplot,
                   pepoch,
                   options.factor,
                   false,
                   true);
    phametron::ResidualPlotOptions plot_options;
    plot_options.device = options.device;
    plot_options.x_label =
        axis_label(options.xplot, false, options.unit_label, "MJD - PEPOCH");
    plot_options.y_label =
        axis_label(options.yplot, true, options.unit_label, "MJD - PEPOCH");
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

void splk_draw_panels(const std::vector<phametron::ResidualPanel>& panels,
                      const std::string& title,
                      const SplkState& state)
{
    if (panels.empty()) {
        cpgeras();
        return;
    }
    cpgeras();
    cpgsci(1);
    const double left = 0.12;
    const double right = 0.82;
    const double bottom = 0.12;
    const double top = 0.80;
    const double span = (top - bottom) / static_cast<double>(panels.size());
    double global_xmin = 0.0;
    double global_xmax = 1.0;
    double global_ymin = 0.0;
    double global_ymax = 1.0;
    bool have = false;
    for (const auto& panel : panels) {
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            const double lo = panel.yerr.size() == panel.y.size()
                                  ? panel.y[i] - panel.yerr[i]
                                  : panel.y[i];
            const double hi = panel.yerr.size() == panel.y.size()
                                  ? panel.y[i] + panel.yerr[i]
                                  : panel.y[i];
            if (!have) {
                global_xmin = global_xmax = panel.x[i];
                global_ymin = lo;
                global_ymax = hi;
                have = true;
            } else {
                global_xmin = std::min(global_xmin, panel.x[i]);
                global_xmax = std::max(global_xmax, panel.x[i]);
                global_ymin = std::min(global_ymin, lo);
                global_ymax = std::max(global_ymax, hi);
            }
        }
    }
    if (!state.autoscale_x && state.have_ranges) {
        global_xmin = state.last_x1;
        global_xmax = state.last_x2;
    }
    if (!state.autoscale_y && state.have_ranges) {
        global_ymin = state.last_y1;
        global_ymax = state.last_y2;
    }
    if (global_xmax <= global_xmin) {
        global_xmin -= 0.5;
        global_xmax += 0.5;
    }
    if (global_ymax <= global_ymin) {
        global_ymin -= 0.5;
        global_ymax += 0.5;
    }
    if (state.autoscale_x) {
        const double pad = 0.05 * (global_xmax - global_xmin);
        global_xmin -= pad;
        global_xmax += pad;
    }
    if (state.autoscale_y) {
        const double pad = 0.10 * (global_ymax - global_ymin);
        global_ymin -= pad;
        global_ymax += pad;
    }
    if (state.options.overlay) {
        cpgsvp(left, right, bottom, top);
        cpgswin(global_xmin, global_xmax, global_ymin, global_ymax);
        cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
        cpglab("MJD - PEPOCH", "Residual (microseconds)", "");
        int colour = 0;
        for (const auto& panel : panels) {
            std::vector<float> px;
            std::vector<float> py;
            for (std::size_t i = 0; i < panel.x.size(); ++i) {
                px.push_back(static_cast<float>(panel.x[i]));
                py.push_back(static_cast<float>(panel.y[i]));
            }
            if (!px.empty()) {
                cpgsci((colour % 5) + 1);
                cpgpt(static_cast<int>(px.size()),
                      px.data(),
                      py.data(),
                      state.font_size > 1.5f ? 17 : 16);
                ++colour;
            }
        }
        cpgsci(1);
    } else {
        for (std::size_t p = 0; p < panels.size(); ++p) {
            const auto& panel = panels[p];
            double xmin = global_xmin;
            double xmax = global_xmax;
            double ymin = global_ymin;
            double ymax = global_ymax;
            if (!state.autoscale_y || !state.autoscale_x) {
                // per-panel y range unless locked by toggles
                ymin = panel.y.empty() ? 0.0 : panel.y[0];
                ymax = ymin;
                for (std::size_t i = 0; i < panel.y.size(); ++i) {
                    ymin = std::min(ymin, panel.y[i]);
                    ymax = std::max(ymax, panel.y[i]);
                }
                if (ymax <= ymin) {
                    ymin -= 0.5;
                    ymax += 0.5;
                }
                const double pad = 0.10 * (ymax - ymin);
                ymin -= pad;
                ymax += pad;
                if (!state.autoscale_y && state.have_ranges) {
                    ymin = state.last_y1;
                    ymax = state.last_y2;
                }
            } else {
                ymin = panel.y.empty() ? 0.0 : panel.y[0];
                ymax = ymin;
                for (std::size_t i = 0; i < panel.y.size(); ++i) {
                    ymin = std::min(ymin, panel.y[i]);
                    ymax = std::max(ymax, panel.y[i]);
                }
                if (ymax <= ymin) {
                    ymin -= 0.5;
                    ymax += 0.5;
                }
                const double pad = 0.10 * (ymax - ymin);
                ymin -= pad;
                ymax += pad;
            }
            const double y0 = bottom + static_cast<double>(panels.size() - 1 - p) * span;
            const double y1 = y0 + span * 0.92;
            cpgsvp(left, right, y0, y1);
            cpgswin(xmin, xmax, ymin, ymax);
            cpgbox("BCNST", 0, 0, "BCNST", 0, 0);
            if (p == 0) {
                cpglab("MJD - PEPOCH", "Residual (microseconds)", "");
            }
            std::vector<float> px;
            std::vector<float> py;
            std::vector<float> pe1;
            std::vector<float> pe2;
            for (std::size_t i = 0; i < panel.x.size(); ++i) {
                px.push_back(static_cast<float>(panel.x[i]));
                py.push_back(static_cast<float>(panel.y[i]));
                if (panel.yerr.size() == panel.y.size()) {
                    pe1.push_back(static_cast<float>(panel.y[i] - panel.yerr[i]));
                    pe2.push_back(static_cast<float>(panel.y[i] + panel.yerr[i]));
                }
            }
            if (!px.empty()) {
                cpgsci(2);
                cpgpt(static_cast<int>(px.size()), px.data(), py.data(), 16);
                cpgerry(static_cast<int>(px.size()),
                        px.data(),
                        pe1.data(),
                        pe2.data(),
                        1);
            }
            cpgsci(1);
            cpgsvp(right + 0.01, 0.99, y0, y1);
            cpgswin(0.0, 1.0, 0.0, 1.0);
            cpgsch(1.0);
            cpgtext(0.0, 0.5, panel.label.c_str());
            cpgsch(state.font_size);
        }
    }
    // Top menu line and bottom status line.
    cpgsvp(0.0, 1.0, 0.80, 1.0);
    cpgswin(0.0, 1.0, 0.0, 1.0);
    cpgsch(0.65f);
    cpgtext(0.01,
            0.55,
            "splk: q quit  p toggle pre/postfit  r write .res  a aspect  f font  "
            "g device  x autoscale-x  y autoscale-y  h help");
    cpgsvp(0.0, 1.0, 0.0, 0.12);
    cpgswin(0.0, 1.0, 0.0, 1.0);
    char status[512];
    std::snprintf(status,
                  sizeof(status),
                  "%s  view=%s  autoscale x=%s y=%s  overlay=%s  aspect=%.3f  "
                  "font=%.2f",
                  title.c_str(),
                  state.show_prefit ? "prefit" : "postfit",
                  state.autoscale_x ? "on" : "off",
                  state.autoscale_y ? "on" : "off",
                  state.options.overlay ? "on" : "off",
                  static_cast<double>(state.aspect),
                  static_cast<double>(state.font_size));
    cpgtext(0.01, 0.35, status);
    cpgsci(1);
    cpgsvp(left, right, bottom, top);
    cpgswin(global_xmin, global_xmax, global_ymin, global_ymax);
    // Update stored ranges for autoscale toggles.
    auto& mutable_state = const_cast<SplkState&>(state);
    mutable_state.last_x1 = global_xmin;
    mutable_state.last_x2 = global_xmax;
    mutable_state.last_y1 = global_ymin;
    mutable_state.last_y2 = global_ymax;
    mutable_state.have_ranges = true;
}

bool splk_write_res_files(const SplkState& state, const std::string& output_dir)
{
    bool ok = true;
    for (std::size_t idx = 0; idx < state.panels.size() && idx < state.models.size();
         ++idx) {
        const SplkModelInfo& model = state.models[idx];
        const auto& panels = state.show_prefit ? state.prefit_panels : state.panels;
        if (idx >= panels.size()) {
            continue;
        }
        const auto& panel = panels[idx];
        std::string path = output_dir.empty() ? std::string(".") : output_dir;
        if (path.back() != '/' && path.back() != '\\') {
            path.push_back('/');
        }
        path += model.name + ".res";
        std::FILE* out = std::fopen(path.c_str(), "w");
        if (out == nullptr) {
            ok = false;
            continue;
        }
        std::fprintf(out, "#PSR %s\n", model.name.c_str());
        std::fprintf(out, "#F0  %.14Lf\n", static_cast<long double>(model.f0));
        std::fprintf(out, "#RAJ %s\n", format_hms(model.raj).c_str());
        std::fprintf(out, "#DECJ %s\n", format_dms(model.decj).c_str());
        for (std::size_t i = 0; i < panel.x.size(); ++i) {
            const double residual_seconds = panel.y[i] * 1.0e-6;
            const double error_seconds =
                panel.yerr.size() == panel.y.size() ? panel.yerr[i] * 1.0e-6 : 0.0;
            std::fprintf(out,
                         "%.5lf %.5lg %.5lg\n",
                         panel.x[i],
                         residual_seconds,
                         error_seconds);
        }
        std::fclose(out);
    }
    return ok;
}

int run_interactive_splk(const pham_host_v1* host, const std::string& output_dir)
{
    SplkState& state = splk_state();
    state.events.clear();
    state.event_index = 0;
    state.scripted = false;
    if (!state.options.keys.empty()) {
        state.events = parse_keys_script(state.options.keys);
        state.scripted = true;
    } else if (!state.options.replay_file.empty()) {
        if (!load_replay_events(state.options.replay_file, state.events)) {
            if (host->log != nullptr) {
                host->log(host->log_user_data,
                          PHAM_PLUGIN_LOG_ERROR,
                          "splk: cannot open replay file");
            }
            return 2;
        }
        state.scripted = true;
    }
    std::FILE* record = nullptr;
    if (!state.options.record_file.empty()) {
        record = std::fopen(state.options.record_file.c_str(), "w");
    }
    bool device_open = false;
    auto open_device = [&](const std::string& device) -> bool {
        if (device_open) {
            cpgend();
            device_open = false;
        }
        prepare_interactive_device_env(device);
        if (cpgbeg(0, device.c_str(), 1, 1) != 1) {
            return false;
        }
        device_open = true;
        cpgpap(0.0f, state.aspect);
        cpgsch(state.font_size);
        cpgslw(2);
        cpgscf(2);
        cpgask(0);
        return true;
    };
    if (!open_device(state.options.device)) {
        if (record != nullptr) {
            std::fclose(record);
        }
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "splk: cannot open PGPLOT device");
        }
        return 3;
    }
    bool quit = false;
    bool need_draw = true;
    while (!quit) {
        if (need_draw) {
            const std::string title =
                state.models.empty() ? std::string("splk") : state.models.front().name;
            splk_draw_panels(state.show_prefit ? state.prefit_panels : state.panels,
                             title,
                             state);
            need_draw = false;
        }
        ScriptEvent event;
        if (state.scripted) {
            if (state.event_index >= state.events.size()) {
                break;
            }
            event = state.events[state.event_index++];
        } else {
            float mx = 0.5f;
            float my = 0.5f;
            int status = cpgcurs(&mx, &my, &event.key);
            if (status != 1 && event.key == '\0') {
                break;
            }
            if (event.key == '\0') {
                continue;
            }
        }
        write_script_event(record, event);
        const char key = event.key;
        if (key == 'q') {
            quit = true;
        } else if (key == 'h' || key == '?') {
            std::printf("Interactive splk keys:\n"
                        "  q quit  p toggle prefit/postfit  r write <PSR>.res\n"
                        "  a set aspect ratio  f set font size  g change device\n"
                        "  x toggle autoscale-x  y toggle autoscale-y\n");
        } else if (key == 'p') {
            state.show_prefit = !state.show_prefit;
            state.have_ranges = false;
            need_draw = true;
        } else if (key == 'r') {
            if (splk_write_res_files(state, output_dir)) {
                std::printf("Wrote .res files\n");
            } else {
                std::printf("Failed to write .res files\n");
            }
        } else if (key == 'x') {
            state.autoscale_x = !state.autoscale_x;
            need_draw = true;
        } else if (key == 'y') {
            state.autoscale_y = !state.autoscale_y;
            need_draw = true;
        } else if (key == 'a') {
            std::string value;
            if (prompt_line("Please enter a new aspect ratio ", value)) {
                const double aspect = std::strtod(value.c_str(), nullptr);
                if (aspect > 0.0) {
                    state.aspect = static_cast<float>(aspect);
                    need_draw = true;
                }
            }
        } else if (key == 'f') {
            std::string value;
            if (prompt_line("Please enter a new font size ", value)) {
                const double font = std::strtod(value.c_str(), nullptr);
                if (font > 0.0) {
                    state.font_size = static_cast<float>(font);
                    if (!open_device(state.options.device)) {
                        break;
                    }
                    need_draw = true;
                }
            }
        } else if (key == 'g') {
            std::string device;
            if (prompt_line("Graphics device: ", device) && !device.empty()) {
                state.options.device = device;
                if (!open_device(device)) {
                    break;
                }
                need_draw = true;
            }
        } else {
            std::printf("Unknown key press %c\n", key);
        }
    }
    if (record != nullptr) {
        std::fclose(record);
    }
    if (device_open) {
        cpgend();
    }
    state.panels.clear();
    state.prefit_panels.clear();
    state.models.clear();
    state.events.clear();
    state.scripted = false;
    return 0;
}

int run_splk(const pham_host_v1* host,
             const pham_dataset_v1* dataset,
             const char* output_dir)
{
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    SplkState& state = splk_state();
    if (host->batch_index == 0) {
        state.panels.clear();
        state.prefit_panels.clear();
        state.models.clear();
        state.options = SplkOptions{};
        state.show_prefit = false;
        state.autoscale_x = true;
        state.autoscale_y = true;
        state.aspect = 0.618f;
        state.font_size = 1.2f;
        state.have_ranges = false;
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
        } else if (std::strcmp(arg, "-interactive") == 0) {
            state.options.interactive = true;
        } else if (std::strcmp(arg, "-keys") == 0) {
            if (const char* value = next()) {
                state.options.keys = value;
            }
        } else if (std::strcmp(arg, "-replay") == 0) {
            if (const char* value = next()) {
                state.options.replay_file = value;
            }
        } else if (std::strcmp(arg, "-record") == 0) {
            if (const char* value = next()) {
                state.options.record_file = value;
            }
        } else if (std::strcmp(arg, "-reswrite") == 0) {
            state.options.writeres = true;
        } else if (std::strcmp(arg, "-outres") == 0
                   || std::strcmp(arg, "-resfile") == 0) {
            if (const char* value = next()) {
                state.options.outres = value;
            }
        } else if (std::strcmp(arg, "-g") == 0 || std::strcmp(arg, "-grdev") == 0) {
            if (const char* value = next()) {
                state.options.device = value;
            }
        } else if (std::strcmp(arg, "-dcm") == 0 || std::strcmp(arg, "-dcf") == 0) {
            next();
        }
    }
    write_requested_res(host,
                        dataset,
                        output_dir != nullptr ? output_dir : ".",
                        state.options.outres,
                        state.options.writeres);
    const double pepoch = param_value(host, "PEPOCH", 0.0);
    const std::string name = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    state.panels.push_back(
        make_panel(dataset, host, name, 3, 2, pepoch, 1.0e6, true, true));
    state.prefit_panels.push_back(
        make_panel(dataset, host, name, 3, 1, pepoch, 1.0e6, true, true));
    SplkModelInfo info;
    info.name = name;
    info.f0 = param_value(host, "F0", 0.0);
    info.raj = param_value(host, "RAJ", 0.0);
    info.decj = param_value(host, "DECJ", 0.0);
    state.models.push_back(info);

    const bool is_last =
        host->batch_count <= 1 || host->batch_index + 1 >= host->batch_count;
    if (!is_last) {
        return 0;
    }
    const bool interactive = state.options.interactive || !state.options.keys.empty()
                             || !state.options.replay_file.empty()
                             || device_is_interactive(state.options.device);
    if (interactive) {
        return run_interactive_splk(host, output_dir != nullptr ? output_dir : ".");
    }
    phametron::ResidualPlotOptions plot_options;
    plot_options.device = state.options.device;
    plot_options.x_label = "MJD - PEPOCH";
    plot_options.y_label = "Residual (microseconds)";
    plot_options.error_bars = true;
    plot_options.overlay = state.options.overlay;
    const bool ok = phametron::plot_multi_residuals(state.panels, plot_options);
    state.panels.clear();
    state.prefit_panels.clear();
    state.models.clear();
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
    "stacked/overlaid residual plots for one or more pulsars (TEMPO2 plotMany, "
    "non-interactive subset)",
    run_plot_many,
    nullptr,
};

const pham_plugin_v1 kPlkPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "plk",
    "1.0.0",
    "residual plot with common TEMPO2 axis modes (plk non-interactive subset)",
    run_plk,
    nullptr,
};

const pham_plugin_v1 kQuickplotPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "quickplot",
    "1.0.0",
    "residual plot with common TEMPO2 axis modes (quickplot non-interactive subset)",
    run_quickplot,
    nullptr,
};

const pham_plugin_v1 kSplkPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "splk",
    "1.0.0",
    "stacked/overlaid residual plots for multiple pulsars (splk non-interactive subset)",
    run_splk,
    nullptr,
};

} // namespace

const pham_plugin_v1& plot_many_descriptor() { return kPlotManyPlugin; }
const pham_plugin_v1& plk_descriptor() { return kPlkPlugin; }
const pham_plugin_v1& quickplot_descriptor() { return kQuickplotPlugin; }
const pham_plugin_v1& splk_descriptor() { return kSplkPlugin; }

} // namespace phametron::plugin_builtins
