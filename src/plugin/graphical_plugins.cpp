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
    std::string outres;
    bool writeres = false;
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
                        "[-lockx a b] [-locky a b] [-outres path|-reswrite]\n",
                        plugin_name);
            return 1;
        } else if (std::strcmp(arg, "-menu") == 0 || std::strcmp(arg, "-setup") == 0
                   || std::strcmp(arg, "-bands") == 0 || std::strcmp(arg, "-colour") == 0
                   || std::strcmp(arg, "-saveonquit") == 0
                   || std::strcmp(arg, "-record") == 0 || std::strcmp(arg, "-replay") == 0
                   || std::strcmp(arg, "-mode") == 0
                   || std::strcmp(arg, "-newparS") == 0) {
            next();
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
    state.panels.push_back(
        make_panel(dataset,
                   host,
                   dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                   3,
                   2,
                   pepoch,
                   1.0e6,
                   true,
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
    plot_options.overlay = state.options.overlay;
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
