// TEMPO2 simulDM plugin — computes DM from simultaneous 10cm (2-4 GHz) and
// 50cm (0.5-0.9 GHz) TOAs (plugin/simulDM_plug.C) and prints the reference
// `Number of dispersion measures calculated` listing. Optional -g DEVICE
// writes a DM-vs-MJD plot via plot_multi_residuals instead of the reference
// interactive "?" device prompt.

#include "builtin_plugins.hpp"

#include "phametron/plot/plot.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

double sat_value(const pham_dataset_v1* dataset, uint32_t i)
{
    if (dataset->sat_mjd != nullptr) {
        return dataset->sat_mjd[i];
    }
    return 0.0;
}

double residual_value(const pham_dataset_v1* dataset,
                      const pham_toa_extras_v1* extras,
                      uint32_t i)
{
    if (extras != nullptr && extras->residual_seconds != nullptr) {
        return static_cast<double>(extras->residual_seconds[i]);
    }
    return dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
}

double
error_value(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->error_seconds != nullptr) {
        return extras->error_seconds[i];
    }
    return dataset->error_seconds != nullptr ? dataset->error_seconds[i] : 0.0;
}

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

int run_simul_dm(const pham_host_v1* host,
                 const pham_dataset_v1* dataset,
                 const char* output_dir)
{
    (void)output_dir;
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    std::string plot_device;
    for (int i = 0; i < host->argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        if ((std::strcmp(arg, "-g") == 0 || std::strcmp(arg, "-grdev") == 0)
            && i + 1 < host->argc && host->argv[i + 1] != nullptr) {
            plot_device = host->argv[++i];
        }
    }
    const double kDmConstLegacy = 2.41e-4;
    const double f10_l = 2000.0;
    const double f10_h = 4000.0;
    const double f50_l = 500.0;
    const double f50_h = 900.0;
    const double simul_time = 120.0 / 86400.0;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const uint32_t n = dataset->n_toas;
    struct DmPoint {
        uint32_t high_id;
        uint32_t low_id;
        double time;
        double dm;
        double dm_error;
    };
    std::vector<DmPoint> points;
    for (uint32_t i = 0; i < n; ++i) {
        if (dataset->freq_mhz == nullptr) {
            break;
        }
        const double fi = dataset->freq_mhz[i];
        if (!(fi > f10_l && fi < f10_h)) {
            continue;
        }
        for (uint32_t j = 0; j < n; ++j) {
            const double fj = dataset->freq_mhz[j];
            if (!(fj > f50_l && fj < f50_h)) {
                continue;
            }
            if (std::fabs(sat_value(dataset, i) - sat_value(dataset, j)) < simul_time) {
                const double denom = std::pow(fj, -2.0) - std::pow(fi, -2.0);
                const double dval = kDmConstLegacy
                                    * (residual_value(dataset, extras, j)
                                       - residual_value(dataset, extras, i))
                                    / denom;
                const double derr =
                    kDmConstLegacy
                    * std::sqrt(std::pow(error_value(dataset, extras, i), 2)
                                + std::pow(error_value(dataset, extras, j), 2))
                    / denom;
                points.push_back({ i,
                                   j,
                                   0.5 * (sat_value(dataset, i) + sat_value(dataset, j)),
                                   dval,
                                   derr });
            }
        }
    }
    std::printf("Number of dispersion measures calculated = %zu\n", points.size());
    for (const DmPoint& point : points) {
        std::printf("%u %u %g %g %g\n",
                    point.high_id,
                    point.low_id,
                    point.time,
                    point.dm,
                    point.dm_error);
    }
    if (!plot_device.empty() && !points.empty()) {
        phametron::ResidualPanel panel;
        panel.label = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
        for (const DmPoint& point : points) {
            panel.x.push_back(point.time);
            panel.y.push_back(point.dm);
            panel.yerr.push_back(point.dm_error);
        }
        phametron::ResidualPlotOptions options;
        options.device = plot_device;
        options.x_label = "MJD";
        options.y_label = "DM";
        options.error_bars = true;
        std::vector<phametron::ResidualPanel> panels;
        panels.push_back(std::move(panel));
        if (!phametron::plot_multi_residuals(panels, options)) {
            if (host->log != nullptr) {
                host->log(host->log_user_data,
                          PHAM_PLUGIN_LOG_ERROR,
                          "simulDM: failed to draw plot");
            }
            return 2;
        }
    }
    return 0;
}

const pham_plugin_v1 kSimulDmPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "simulDM",
    "1.0.0",
    "simultaneous 10cm/50cm dispersion measures (TEMPO2 simulDM)",
    run_simul_dm,
    nullptr,
};

} // namespace

const pham_plugin_v1& simul_dm_descriptor() { return kSimulDmPlugin; }

} // namespace phametron::plugin_builtins
