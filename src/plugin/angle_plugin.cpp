// TEMPO2 angle plugin — pairwise angular separation (degrees) between the
// pulsars of a multi-model run, written to `angles` in the same
// p1 > p2 order as plugin/angle_plug.C.

#include "builtin_plugins.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

struct AngleEntry {
    std::string name;
    double raj = 0.0;
    double decj = 0.0;
};

std::vector<AngleEntry>& angle_state()
{
    static std::vector<AngleEntry> entries;
    return entries;
}

std::string output_path(const char* output_dir, const char* filename)
{
    const std::string dir =
        (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    std::string result = dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename != nullptr ? filename : "";
    return result;
}

double psrangle(double centre_long, double centre_lat, double psr_long, double psr_lat)
{
    const double deg2rad = M_PI / 180.0;
    const double dlon = psr_long - centre_long;
    const double dlat = psr_lat - centre_lat;
    const double a =
        std::pow(std::sin(dlat / 2.0), 2)
        + std::cos(centre_lat) * std::cos(psr_lat) * std::pow(std::sin(dlon / 2.0), 2);
    if (a == 1.0) {
        return M_PI / deg2rad;
    }
    return 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a)) / deg2rad;
}

int run_angle(const pham_host_v1* host,
              const pham_dataset_v1* dataset,
              const char* output_dir)
{
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    std::vector<AngleEntry>& entries = angle_state();
    if (host->batch_index == 0) {
        entries.clear();
    }
    AngleEntry entry;
    entry.name = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    if (host->get_parameter != nullptr) {
        pham_parameter_v1 parameter{};
        if (host->get_parameter(host->parameter_user_data, "RAJ", &parameter) != 0) {
            entry.raj = static_cast<double>(parameter.value);
        }
        parameter = pham_parameter_v1{};
        if (host->get_parameter(host->parameter_user_data, "DECJ", &parameter) != 0) {
            entry.decj = static_cast<double>(parameter.value);
        }
    }
    entries.push_back(entry);
    const bool is_last =
        host->batch_count <= 1 || host->batch_index + 1 >= host->batch_count;
    if (!is_last) {
        return 0;
    }
    const std::string path = output_path(output_dir, "angles");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "angle: cannot open angles output file");
        }
        entries.clear();
        return 2;
    }
    for (std::size_t p1 = 0; p1 < entries.size(); ++p1) {
        for (std::size_t p2 = 0; p2 < p1; ++p2) {
            const double angle = psrangle(entries[p1].raj,
                                          entries[p1].decj,
                                          entries[p2].raj,
                                          entries[p2].decj);
            std::fprintf(out,
                         "%s\t%s\t%f\n",
                         entries[p1].name.c_str(),
                         entries[p2].name.c_str(),
                         angle);
        }
    }
    std::fclose(out);
    entries.clear();
    return 0;
}

const pham_plugin_v1 kAnglePlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "angle",
    "1.0.0",
    "pairwise angular separations of pulsar positions (TEMPO2 angle)",
    run_angle,
    nullptr,
};

} // namespace

const pham_plugin_v1& angle_descriptor() { return kAnglePlugin; }

} // namespace phametron::plugin_builtins
