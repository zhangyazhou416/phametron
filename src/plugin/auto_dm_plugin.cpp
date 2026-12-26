// TEMPO2 autoDM output plugin: configure a DMMODEL DM/CM grid on the host
// model and write <PSR>_dm.par (plugin/autoDM_plug.C semantics; the grid
// algorithm lives in fit/auto_dm.cpp).

#include "builtin_plugins.hpp"

#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace phametron::plugin_builtins {

namespace {

std::string output_path(const char* output_dir, const std::string& filename)
{
    if (!filename.empty() && filename[0] == '/') {
        return filename;
    }
    const std::string dir =
        (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    std::string result = dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename;
    return result;
}

int run_auto_dm(const pham_host_v1* host,
                const pham_dataset_v1* dataset,
                const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    double dm_dt = 100.0;
    double cm_dt = 100.0;
    int mode = 1;
    const int argc = host != nullptr ? host->argc : 0;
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
        if (std::strcmp(arg, "-dt") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return 2;
            }
            dm_dt = std::atof(value);
            cm_dt = dm_dt;
        } else if (std::strcmp(arg, "-DMdt") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return 2;
            }
            dm_dt = std::atof(value);
        } else if (std::strcmp(arg, "-CMdt") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return 2;
            }
            cm_dt = std::atof(value);
        } else if (std::strcmp(arg, "-mode") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return 2;
            }
            mode = std::atoi(value);
        } else if (std::strcmp(arg, "-f") == 0) {
            // Legacy standalone -f par tim; the host already loaded them.
            next();
            next();
        }
    }
    if (!(dm_dt > 0.0) || !(cm_dt > 0.0) || (mode != 1 && mode != 2)) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "autoDM: invalid -dt/-DMdt/-CMdt/-mode arguments");
        }
        return 2;
    }
    if (host == nullptr || host->apply_auto_dm == nullptr) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "autoDM: host has no autoDM service");
        }
        return 3;
    }
    const std::string name =
        dataset->pulsar_name != nullptr ? dataset->pulsar_name : "pulsar";
    const std::string path = output_path(output_dir, name + "_dm.par");
    if (host->apply_auto_dm(host->auto_dm_user_data, dm_dt, cm_dt, mode, path.c_str())
        == 0) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "autoDM: failed to configure/write the DMMODEL par");
        }
        return 4;
    }
    return 0;
}

const pham_plugin_v1 kAutoDmPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "autoDM",
    "1.0.0",
    "build a DMMODEL DM/CM grid and write <PSR>_dm.par (TEMPO2 autoDM)",
    run_auto_dm,
    nullptr,
};

} // namespace

const pham_plugin_v1& auto_dm_descriptor() { return kAutoDmPlugin; }

} // namespace phametron::plugin_builtins
