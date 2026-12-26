// TEMPO2 stridefit2 plugin — parses the reference options and delegates the
// sliding-window fits to the host apply_stridefit service
// (fit/stridefit.cpp implements the engine and writes stridefit.out).

#include "builtin_plugins.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

int run_stridefit2(const pham_host_v1* host,
                   const pham_dataset_v1* dataset,
                   const char* output_dir)
{
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    double dt = 100.0;
    double width = 100.0;
    double start = 0.0;
    double end = 999999.0;
    bool delta = false;
    bool delta_epoch = false;
    bool pars = false;
    std::vector<std::string> params;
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
        } else if (std::strcmp(arg, "-dt") == 0) {
            if (const char* v = next()) {
                dt = std::atof(v);
            }
        } else if (std::strcmp(arg, "-width") == 0) {
            if (const char* v = next()) {
                width = std::atof(v);
            }
        } else if (std::strcmp(arg, "-start") == 0) {
            if (const char* v = next()) {
                start = std::atof(v);
            }
        } else if (std::strcmp(arg, "-end") == 0) {
            if (const char* v = next()) {
                end = std::atof(v);
            }
        } else if (std::strcmp(arg, "-delta") == 0) {
            delta = true;
        } else if (std::strcmp(arg, "-delta_epoch") == 0) {
            delta = true;
            delta_epoch = true;
        } else if (std::strcmp(arg, "-pars") == 0) {
            pars = true;
        } else if (std::strcmp(arg, "-param") == 0) {
            if (const char* v = next()) {
                params.emplace_back(v);
            }
        } else if (std::strcmp(arg, "-help") == 0 || std::strcmp(arg, "-h") == 0) {
            std::printf("stridefit2: -start mjd -end mjd -dt days -width days "
                        "-param label [-delta] [-delta_epoch] [-pars]\n");
            return 0;
        }
    }
    if (params.empty()) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "stridefit2: at least one -param is required");
        }
        return 2;
    }
    if (host->apply_stridefit == nullptr) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "stridefit2: host has no stridefit service");
        }
        return 3;
    }
    pham_stridefit_request_v1 request{};
    request.struct_size = static_cast<uint32_t>(sizeof(pham_stridefit_request_v1));
    request.n_params = static_cast<uint32_t>(params.size());
    request.delta = delta ? 1 : 0;
    request.delta_correct_epoch = delta_epoch ? 1 : 0;
    request.write_pars = pars ? 1 : 0;
    request.start = start;
    request.end = end;
    request.dt = dt;
    request.width = width;
    request.par_path = nullptr;
    request.tim_path = nullptr;
    request.output_dir = output_dir != nullptr ? output_dir : ".";
    std::vector<const char*> param_ptrs;
    for (const std::string& p : params) {
        param_ptrs.push_back(p.c_str());
    }
    request.params = param_ptrs.data();
    if (host->apply_stridefit(host->stridefit_user_data, &request) == 0) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "stridefit2: sliding-window fit failed");
        }
        return 4;
    }
    return 0;
}

const pham_plugin_v1 kStridefit2Plugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "stridefit2",
    "1.0.0",
    "sliding-window parameter fits writing stridefit.out (TEMPO2 stridefit2)",
    run_stridefit2,
    nullptr,
};

} // namespace

const pham_plugin_v1& stridefit2_descriptor() { return kStridefit2Plugin; }

} // namespace phametron::plugin_builtins
