// TEMPO2 add_pulseNumber output plugin: append/replace the -pn flag on every
// TOA with pulseN - pulseN[0] (and remove any -pnadd flags), writing
// withpn.tim through the host's tim-editor callback.

#include "builtin_plugins.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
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

std::string output_path(const char* output_dir, const char* filename)
{
    if (filename != nullptr && filename[0] == '/') {
        return filename;
    }
    const std::string dir =
        (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    std::string result = dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename != nullptr ? filename : "";
    return result;
}

int run_add_pulse_number(const pham_host_v1* host,
                         const pham_dataset_v1* dataset,
                         const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    if (host == nullptr || host->struct_size < sizeof(pham_host_v1)
        || host->write_tim_with_flag == nullptr) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "add_pulseNumber: host has no tim writer callback");
        }
        return 2;
    }
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const uint32_t n = dataset->n_toas;
    const long long base = (extras != nullptr && extras->pulse_number != nullptr && n > 0)
                               ? extras->pulse_number[0]
                               : 0;
    std::vector<std::string> values(n);
    std::vector<const char*> value_ptrs(n, nullptr);
    for (uint32_t i = 0; i < n; ++i) {
        const long long pn = (extras != nullptr && extras->pulse_number != nullptr)
                                 ? extras->pulse_number[i]
                                 : 0;
        values[i] = std::to_string(pn - base);
        value_ptrs[i] = values[i].c_str();
    }
    const std::string path = output_path(output_dir, "withpn.tim");
    if (host->write_tim_with_flag(host->tim_editor_user_data,
                                  path.c_str(),
                                  "-pn",
                                  value_ptrs.empty() ? nullptr : value_ptrs.data(),
                                  "-pnadd")
        == 0) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "add_pulseNumber: failed to write withpn.tim");
        }
        return 3;
    }
    return 0;
}

const pham_plugin_v1 kAddPulseNumberPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "add_pulseNumber",
    "1.0.0",
    "write withpn.tim with -pn pulse-number flags (TEMPO2 add_pulseNumber)",
    run_add_pulse_number,
    nullptr,
};

} // namespace

const pham_plugin_v1& add_pulse_number_descriptor() { return kAddPulseNumberPlugin; }

} // namespace phametron::plugin_builtins
