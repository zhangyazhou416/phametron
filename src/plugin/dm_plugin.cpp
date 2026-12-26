// TEMPO2 dm plugin — parses -t/-fitf0 (plus optional -g plotting extension)
// and delegates each stride's DM fit to the host apply_dm_stride service,
// writing dmvals.dat (epoch DM DM_error stride_index).

#include "builtin_plugins.hpp"

#include "phametron/plot/plot.hpp"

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

struct DmBlock {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
};

std::string output_path(const char* output_dir, const char* filename)
{
    const std::string dir =
        (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    if (filename != nullptr && filename[0] == '/') {
        return filename;
    }
    std::string result = dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename != nullptr ? filename : "";
    return result;
}

int run_dm(const pham_host_v1* host,
           const pham_dataset_v1* dataset,
           const char* output_dir)
{
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    std::string time_list;
    bool fit_f0 = false;
    std::string plot_device;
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
        } else if (std::strcmp(arg, "-t") == 0) {
            if (const char* v = next()) {
                time_list = v;
            }
        } else if (std::strcmp(arg, "-fitf0") == 0) {
            fit_f0 = true;
        } else if (std::strcmp(arg, "-g") == 0 || std::strcmp(arg, "-grdev") == 0) {
            if (const char* v = next()) {
                plot_device = v;
            }
        }
    }
    if (time_list.empty()) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "dm: require -t <stride time list file>");
        }
        return 2;
    }
    if (host->apply_dm_stride == nullptr) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "dm: host has no dm stride service");
        }
        return 3;
    }
    std::ifstream in(time_list);
    if (!in) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "dm: cannot open stride list file");
        }
        return 2;
    }
    std::vector<DmBlock> blocks;
    std::string line;
    while (std::getline(in, line)) {
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#') {
            continue;
        }
        std::istringstream stream(line.substr(first));
        DmBlock block;
        if (!(stream >> block.mjd1 >> block.mjd2)) {
            continue;
        }
        blocks.push_back(block);
    }
    const std::string path = output_path(output_dir, "dmvals.dat");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 4;
    }
    std::vector<phametron::ResidualPanel> plot_panels;
    phametron::ResidualPanel panel;
    panel.label = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    for (std::size_t block_index = 0; block_index < blocks.size(); ++block_index) {
        pham_dm_request_v1 request{};
        request.struct_size = static_cast<uint32_t>(sizeof(pham_dm_request_v1));
        request.stride_index = static_cast<uint32_t>(block_index);
        request.fit_f0 = fit_f0 ? 1 : 0;
        request.mjd1 = blocks[block_index].mjd1;
        request.mjd2 = blocks[block_index].mjd2;
        request.par_path = nullptr;
        request.tim_path = nullptr;
        pham_dm_result_v1 result{};
        result.struct_size = static_cast<uint32_t>(sizeof(pham_dm_result_v1));
        if (host->apply_dm_stride(host->dm_user_data, &request, &result) == 0) {
            std::fclose(out);
            if (host->log != nullptr) {
                host->log(host->log_user_data,
                          PHAM_PLUGIN_LOG_ERROR,
                          "dm: stride fit failed");
            }
            return 5;
        }
        if (result.nfit > 2) {
            std::fprintf(out,
                         "%g %g %g %u\n",
                         result.epoch_mjd,
                         result.dm,
                         result.dm_error,
                         static_cast<unsigned>(block_index));
            panel.x.push_back(result.epoch_mjd);
            panel.y.push_back(result.dm);
            panel.yerr.push_back(result.dm_error);
        }
    }
    std::fclose(out);
    if (!plot_device.empty() && !panel.x.empty()) {
        phametron::ResidualPlotOptions plot_options;
        plot_options.device = plot_device;
        plot_options.x_label = "MJD";
        plot_options.y_label = "DM";
        plot_options.error_bars = true;
        plot_panels.push_back(std::move(panel));
        if (!phametron::plot_multi_residuals(plot_panels, plot_options)) {
            if (host->log != nullptr) {
                host->log(host->log_user_data,
                          PHAM_PLUGIN_LOG_ERROR,
                          "dm: failed to draw DM plot");
            }
            return 6;
        }
    }
    return 0;
}

const pham_plugin_v1 kDmPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "dm",
    "1.0.0",
    "per-stride DM fits writing dmvals.dat (TEMPO2 dm plugin)",
    run_dm,
    nullptr,
};

} // namespace

const pham_plugin_v1& dm_descriptor() { return kDmPlugin; }

} // namespace phametron::plugin_builtins
