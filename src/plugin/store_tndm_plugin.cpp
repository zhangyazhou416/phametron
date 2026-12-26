// TEMPO2 storeTNDM output plugin: write tndm_offset.txt and tndm.tim with
// -dmo flags carrying TNDMSignal * DM_CONST * (freqSSB/1e6)^2.

#include "builtin_plugins.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

constexpr double kDmConst = 2.41e-4;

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

int run_store_tndm(const pham_host_v1* host,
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
                      "storeTNDM: host has no tim writer callback");
        }
        return 2;
    }
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const uint32_t n = dataset->n_toas;
    const std::string offset_path = output_path(output_dir, "tndm_offset.txt");
    std::FILE* out = std::fopen(offset_path.c_str(), "w");
    if (out == nullptr) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "storeTNDM: unable to open tndm_offset.txt");
        }
        return 3;
    }
    std::vector<std::string> values(n);
    std::vector<const char*> value_ptrs(n, nullptr);
    for (uint32_t i = 0; i < n; ++i) {
        const double freq =
            (extras != nullptr && extras->freq_ssb_hz != nullptr)
                ? extras->freq_ssb_hz[i]
                : ((dataset->freq_mhz != nullptr) ? dataset->freq_mhz[i] * 1.0e6 : 0.0);
        const double signal = (extras != nullptr && extras->tn_dm_signal != nullptr)
                                  ? extras->tn_dm_signal[i]
                                  : 0.0;
        const double dm_offset = signal * (kDmConst * std::pow(freq / 1.0e6, 2.0));
        char buffer[128];
        std::snprintf(buffer, sizeof(buffer), "%lg", dm_offset);
        values[i] = buffer;
        value_ptrs[i] = values[i].c_str();
        const int deleted = dataset->deleted != nullptr ? dataset->deleted[i] : 0;
        if (deleted != 0) {
            continue;
        }
        const long double sat = (extras != nullptr && extras->sat_mjd != nullptr)
                                    ? extras->sat_mjd[i]
                                    : static_cast<long double>(dataset->sat_mjd != nullptr
                                                                   ? dataset->sat_mjd[i]
                                                                   : 0.0);
        std::fprintf(out, "%.15Lf %lg %lg\n", sat, dm_offset, signal);
    }
    std::fclose(out);

    const std::string tim_path = output_path(output_dir, "tndm.tim");
    if (host->write_tim_with_flag(host->tim_editor_user_data,
                                  tim_path.c_str(),
                                  "-dmo",
                                  value_ptrs.empty() ? nullptr : value_ptrs.data(),
                                  nullptr)
        == 0) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "storeTNDM: failed to write tndm.tim");
        }
        return 4;
    }
    return 0;
}

const pham_plugin_v1 kStoreTndmPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "storeTNDM",
    "1.0.0",
    "write tndm_offset.txt and tndm.tim with -dmo flags (TEMPO2 storeTNDM)",
    run_store_tndm,
    nullptr,
};

} // namespace

const pham_plugin_v1& store_tndm_descriptor() { return kStoreTndmPlugin; }

} // namespace phametron::plugin_builtins
