// TEMPO2 exportres output plugin, ported to the pure-C plugin ABI.
//
// Reference: plugin/exportres_plug.C. Writes out.res with the columns
//
//   SAT  residual*F0  toaErr*F0*1e-6  pulseN-pulseN0  archive
//   residual  toaErr*1e-6  BAT  freqSSB*1e-6  TNRed TNDM TNChrom SWGP
//
// skipping deleted TOAs and TOAs outside START/FINISH when those parameters
// are set. Output formatting is kept verbatim from the reference.

#include "builtin_plugins.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>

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

bool query_parameter(const pham_host_v1* host, const char* name, pham_parameter_v1& out)
{
    out = pham_parameter_v1{};
    if (host == nullptr || host->get_parameter == nullptr) {
        return false;
    }
    return host->get_parameter(host->parameter_user_data, name, &out) != 0;
}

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

double array_value(const double* values, uint32_t i, double fallback = 0.0)
{
    return values != nullptr ? values[i] : fallback;
}

int run_exportres(const pham_host_v1* host,
                  const pham_dataset_v1* dataset,
                  const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const std::string path = output_path(output_dir, "out.res");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 2;
    }

    pham_parameter_v1 f0_param;
    query_parameter(host, "F0", f0_param);
    const double f0 = static_cast<double>(f0_param.value);

    pham_parameter_v1 start_param;
    pham_parameter_v1 finish_param;
    const bool start_set =
        query_parameter(host, "START", start_param) && start_param.is_set != 0;
    const bool finish_set =
        query_parameter(host, "FINISH", finish_param) && finish_param.is_set != 0;

    const long long pulse0 =
        (extras != nullptr && extras->pulse_number != nullptr && dataset->n_toas > 0)
            ? extras->pulse_number[0]
            : 0;

    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const long double sat =
            (extras != nullptr && extras->sat_mjd != nullptr)
                ? extras->sat_mjd[i]
                : static_cast<long double>(array_value(dataset->sat_mjd, i));
        if (start_set && sat < start_param.value) {
            continue;
        }
        if (finish_set && sat > finish_param.value) {
            continue;
        }
        if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
            continue;
        }

        const long double residual =
            (extras != nullptr && extras->residual_seconds != nullptr)
                ? extras->residual_seconds[i]
                : static_cast<long double>(array_value(dataset->residual_seconds, i));
        const double error_us = (extras != nullptr && extras->error_us != nullptr)
                                    ? extras->error_us[i]
                                    : array_value(dataset->error_seconds, i) * 1.0e6;
        const long double bat =
            (extras != nullptr && extras->bat_mjd != nullptr)
                ? extras->bat_mjd[i]
                : static_cast<long double>(array_value(dataset->bat_mjd, i));
        const double freq_ssb = (extras != nullptr && extras->freq_ssb_hz != nullptr)
                                    ? extras->freq_ssb_hz[i]
                                    : array_value(dataset->freq_mhz, i) * 1.0e6;
        const char* archive = (extras != nullptr && extras->archive != nullptr
                               && extras->archive[i] != nullptr)
                                  ? extras->archive[i]
                                  : "";
        const long long pn = (extras != nullptr && extras->pulse_number != nullptr)
                                 ? extras->pulse_number[i] - pulse0
                                 : 0;
        const double tn_red =
            extras != nullptr ? array_value(extras->tn_red_signal, i) : 0.0;
        const double tn_dm =
            extras != nullptr ? array_value(extras->tn_dm_signal, i) : 0.0;
        const double tn_chrom =
            extras != nullptr ? array_value(extras->tn_chrom_signal, i) : 0.0;
        const double swgp = extras != nullptr ? array_value(extras->swgp_signal, i) : 0.0;

        std::fprintf(out,
                     "%.15Lf %lf %lf %lld %s %lg %lg %.15Lf %8.3lf %.15lg %.15lg "
                     "%.15lg %.15lg\n",
                     sat,
                     static_cast<double>(residual) * f0,
                     error_us * f0 * 1.0e-6,
                     pn,
                     archive,
                     static_cast<double>(residual),
                     error_us * 1.0e-6,
                     bat,
                     freq_ssb * 1.0e-6,
                     tn_red,
                     tn_dm,
                     tn_chrom,
                     swgp);
    }
    std::fclose(out);
    return 0;
}

const pham_plugin_v1 kExportresPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "exportres",
    "1.0.0",
    "write out.res (TEMPO2 exportres format)",
    run_exportres,
    nullptr,
};

} // namespace

const pham_plugin_v1& exportres_descriptor() { return kExportresPlugin; }

} // namespace phametron::plugin_builtins
