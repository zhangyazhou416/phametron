// Test fixture for the runtime analysis-plugin C ABI (see
// include/phametron/plugin/plugin_api.h). Exports pham_plugin_entry_v1 and
// writes a deterministic dump of the dataset so the host test can verify the
// ABI handoff end to end.

#include "phametron/plugin/plugin_api.h"

#include <cstdio>
#include <string>
#include <vector>

namespace {

int run_analysis(const pham_host_v1* host,
                 const pham_dataset_v1* dataset,
                 const char* output_dir)
{
    if (host == nullptr || dataset == nullptr || output_dir == nullptr) {
        return 10;
    }
    if (host->abi_version != PHAM_PLUGIN_ABI_VERSION
        || host->struct_size < sizeof(pham_host_v1)) {
        return 11;
    }
    if (dataset->struct_size < sizeof(pham_dataset_v1)) {
        return 12;
    }
    if (host->log != nullptr) {
        host->log(host->log_user_data,
                  PHAM_PLUGIN_LOG_INFO,
                  "test_runtime_plugin: writing dataset dump");
    }
    const std::string path = std::string(output_dir) + "/test_plugin_output.txt";
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 20;
    }
    std::fprintf(out,
                 "plugin=test_runtime_plugin\npulsar=%s\nn=%u\n",
                 dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                 dataset->n_toas);
    std::fprintf(out, "argc=%d\n", host->argc);
    for (int i = 0; i < host->argc; ++i) {
        const char* arg =
            host->argv != nullptr && host->argv[i] != nullptr ? host->argv[i] : "";
        std::fprintf(out, "argv=%s\n", arg);
    }
    if (host->get_parameter != nullptr) {
        pham_parameter_v1 parameter{};
        if (host->get_parameter(host->parameter_user_data, "F0", &parameter) != 0) {
            std::fprintf(out, "F0=%.12Lg is_set=%d\n", parameter.value, parameter.is_set);
        }
    }
    std::fprintf(out, "batch=%d/%d\n", host->batch_index, host->batch_count);
    if (host->write_tim_edited != nullptr) {
        const uint32_t n = dataset->n_toas;
        std::vector<const char*> values(n, nullptr);
        std::vector<int32_t> deleted(n, 0);
        if (n > 0) {
            values[0] = "outlier";
        }
        if (n > 1) {
            deleted[1] = 1;
        }
        if (n > 2) {
            values[2] = "";
        }
        pham_tim_flag_edit_v1 edit{};
        edit.struct_size = static_cast<uint32_t>(sizeof(pham_tim_flag_edit_v1));
        edit.remove_existing = 1;
        edit.flag_name = "-distrust";
        edit.values = values.empty() ? nullptr : values.data();
        const char* remove_flags[1] = { "-old" };
        const std::string edit_path = std::string(output_dir) + "/edit_test.tim";
        const int ret = host->write_tim_edited(host->tim_edited_user_data,
                                               edit_path.c_str(),
                                               deleted.empty() ? nullptr : deleted.data(),
                                               n,
                                               &edit,
                                               1,
                                               remove_flags,
                                               1);
        std::fprintf(out, "edit_ret=%d\n", ret);
    }
    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const char* site = (dataset->sites != nullptr && dataset->sites[i] != nullptr)
                               ? dataset->sites[i]
                               : "";
        std::fprintf(out,
                     "%.6f %.6f %.12g %.12g %.6f %d %s\n",
                     dataset->sat_mjd != nullptr ? dataset->sat_mjd[i] : 0.0,
                     dataset->bat_mjd != nullptr ? dataset->bat_mjd[i] : 0.0,
                     dataset->residual_seconds != nullptr ? dataset->residual_seconds[i]
                                                          : 0.0,
                     dataset->error_seconds != nullptr ? dataset->error_seconds[i] : 0.0,
                     dataset->freq_mhz != nullptr ? dataset->freq_mhz[i] : 0.0,
                     dataset->deleted != nullptr ? dataset->deleted[i] : 0,
                     site);
    }
    std::fclose(out);
    return 0;
}

const pham_plugin_v1 kTestPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "test_runtime_plugin",
    "0.1.0",
    "phametron plugin ABI test fixture",
    run_analysis,
    nullptr,
};

} // namespace

extern "C" PHAM_PLUGIN_EXPORT const pham_plugin_v1*
pham_plugin_entry_v1(uint32_t host_abi_version)
{
    if (host_abi_version != PHAM_PLUGIN_ABI_VERSION) {
        return nullptr;
    }
    return &kTestPlugin;
}
