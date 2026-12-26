// TEMPO2 averageData plugin (partial port): average TOAs into pseudo-TOAs in
// avpts.tim using -t stride files, -autoblock or -blockInterval. The
// reference plugin re-reads par/tim per stride, re-epochs and refits F0/phase;
// this built-in version operates on the host's loaded model/snapshot and
// computes the block offset uncertainty from the residual scatter.

#include "builtin_plugins.hpp"

#include <algorithm>
#include <cmath>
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

struct Block {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
};

struct BlockOptions {
    std::string time_list;
    bool fit_f0 = false;
    bool autoblock = false;
    bool block_interval_set = false;
    double block_interval = -1.0;
    double auto_block_gap = 1.0;
    int req_points = 1;
    std::vector<std::string> add_flags;
    bool add_text_set = false;
    std::string add_text;
};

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

long double
sat_at(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->sat_mjd != nullptr) {
        return extras->sat_mjd[i];
    }
    return dataset->sat_mjd != nullptr ? static_cast<long double>(dataset->sat_mjd[i])
                                       : 0.0L;
}

int parse_args(const pham_host_v1* host, BlockOptions& opts)
{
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
        if (std::strcmp(arg, "-f") == 0) {
            next();
            next();
        } else if (std::strcmp(arg, "-t") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.time_list = value;
        } else if (std::strcmp(arg, "-fitf0") == 0) {
            opts.fit_f0 = true;
        } else if (std::strcmp(arg, "-autoblock") == 0) {
            opts.autoblock = true;
        } else if (std::strcmp(arg, "-blockInterval") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.block_interval = std::atof(value);
            opts.block_interval_set = true;
        } else if (std::strcmp(arg, "-gap") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.auto_block_gap = std::atof(value);
        } else if (std::strcmp(arg, "-reqPoints") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.req_points = std::atoi(value);
        } else if (std::strcmp(arg, "-addFlag") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.add_flags.push_back(value);
        } else if (std::strcmp(arg, "-addText") == 0) {
            const char* value = next();
            if (value == nullptr) {
                return -1;
            }
            opts.add_text = value;
            opts.add_text_set = true;
        }
    }
    return 0;
}

std::string
flag_value_of(const pham_toa_extras_v1* extras, uint32_t i, const std::string& flag_id)
{
    if (extras == nullptr || extras->flag_offsets == nullptr
        || extras->flag_names == nullptr || extras->flag_values == nullptr) {
        return "unknown";
    }
    for (uint32_t k = extras->flag_offsets[i]; k < extras->flag_offsets[i + 1]; ++k) {
        const char* name = extras->flag_names[k];
        const char* value = extras->flag_values[k];
        if (name != nullptr && flag_id == name && value != nullptr) {
            return value;
        }
    }
    return "unknown";
}

std::vector<Block> build_blocks(const pham_dataset_v1* dataset,
                                const pham_toa_extras_v1* extras,
                                const BlockOptions& opts,
                                bool& ok)
{
    std::vector<Block> blocks;
    ok = true;
    if (!opts.time_list.empty()) {
        std::ifstream in(opts.time_list);
        if (!in) {
            ok = false;
            return blocks;
        }
        std::string line;
        while (std::getline(in, line)) {
            const std::size_t first = line.find_first_not_of(" \t\r");
            if (first == std::string::npos || line[first] == '#') {
                continue;
            }
            std::istringstream stream(line.substr(first));
            Block block;
            std::string rest;
            if (!(stream >> block.mjd1 >> block.mjd2)) {
                continue;
            }
            blocks.push_back(block);
        }
        return blocks;
    }
    if (!opts.autoblock && !(opts.block_interval_set && opts.block_interval > 0.0)) {
        ok = false;
        return blocks;
    }
    const uint32_t n = dataset->n_toas;
    if (n == 0) {
        return blocks;
    }
    std::vector<uint32_t> order(n);
    for (uint32_t i = 0; i < n; ++i) {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return sat_at(dataset, extras, a) < sat_at(dataset, extras, b);
    });
    std::vector<double> sats;
    sats.reserve(n);
    for (uint32_t idx : order) {
        sats.push_back(static_cast<double>(sat_at(dataset, extras, idx)));
    }
    if (opts.autoblock) {
        double start = sats.front() - 0.01;
        for (std::size_t i = 1; i < sats.size(); ++i) {
            if (sats[i] - sats[i - 1] > opts.auto_block_gap) {
                blocks.push_back({ start, sats[i - 1] + 0.1 });
                start = sats[i] - 0.1;
            }
        }
        return blocks;
    }
    const double interval = opts.block_interval;
    const int req = std::max(1, opts.req_points);
    std::vector<double> mjd1(n + 1, 0.0);
    std::vector<double> mjd2(n + 1, 0.0);
    std::size_t n_stride = 0;
    int n_pts = 1;
    double stride_start = sats.front() - 1e-6;
    mjd1[0] = sats.front() - 1e-6;
    for (std::size_t i = 1; i < sats.size(); ++i) {
        if (sats[i] - stride_start > interval) {
            mjd2[n_stride] = sats[i - 1] + 1e-6;
            stride_start = sats[i - 1] + 1e-6;
            if (n_pts >= req) {
                ++n_stride;
            }
            mjd1[n_stride] = sats[i] - 1e-6;
            n_pts = 0;
        }
        if (sats[i] - sats[i - 1] > opts.auto_block_gap) {
            mjd2[n_stride] = sats[i - 1] + 1e-6;
            stride_start = sats[i - 1] + 1e-6;
            if (n_pts >= req) {
                ++n_stride;
            }
            mjd1[n_stride] = sats[i] - 1e-6;
            n_pts = 0;
        }
        ++n_pts;
    }
    for (std::size_t i = 0; i < n_stride; ++i) {
        blocks.push_back({ mjd1[i], mjd2[i] });
    }
    return blocks;
}

int run_average_data(const pham_host_v1* host,
                     const pham_dataset_v1* dataset,
                     const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    BlockOptions opts;
    if (parse_args(host, opts) != 0) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "averageData: invalid option arguments");
        }
        return 2;
    }
    if (opts.autoblock && opts.block_interval_set && opts.block_interval > 0.0) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "averageData: choose either -autoblock or -blockInterval");
        }
        return 2;
    }
    bool blocks_ok = true;
    const std::vector<Block> blocks =
        build_blocks(dataset, extras_of(dataset), opts, blocks_ok);
    if (!blocks_ok) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "averageData: require at least one stride (-t), -autoblock "
                      "or -blockInterval");
        }
        return 2;
    }
    const pham_toa_extras_v1* extras = extras_of(dataset);
    const std::string path = output_path(output_dir, "avpts.tim");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 3;
    }
    std::fprintf(out, "FORMAT 1\n");
    const uint32_t n = dataset->n_toas;
    for (std::size_t block_index = 0; block_index < blocks.size(); ++block_index) {
        const Block& block = blocks[block_index];
        std::vector<uint32_t> selected;
        long double sum_sat = 0.0L;
        for (uint32_t i = 0; i < n; ++i) {
            const long double sat = sat_at(dataset, extras, i);
            if (static_cast<double>(sat) >= block.mjd1
                && static_cast<double>(sat) < block.mjd2) {
                selected.push_back(i);
                sum_sat += sat;
            }
        }
        if (selected.empty()) {
            continue;
        }
        const long double centre = sum_sat / static_cast<long double>(selected.size());
        // Replicate the reference closest-TOA scan, including its use of
        // obsn[i] (i = stride index) when resetting the distance.
        uint32_t closest = selected.front();
        double best_distance =
            std::fabs(static_cast<double>(sat_at(dataset, extras, closest))
                      - static_cast<double>(centre));
        for (std::size_t k = 1; k < selected.size(); ++k) {
            const uint32_t i = selected[k];
            const double dist = std::fabs(static_cast<double>(sat_at(dataset, extras, i))
                                          - static_cast<double>(centre));
            if (dist < best_distance) {
                best_distance = dist;
                closest = i;
                if (block_index < selected.size()) {
                    best_distance =
                        std::fabs(static_cast<double>(
                                      sat_at(dataset, extras, selected[block_index]))
                                  - static_cast<double>(centre));
                }
            }
        }
        const int nav = static_cast<int>(selected.size());

        // Block residual scatter -> offset uncertainty (unweighted ZERO fit:
        // offset_e = sqrt(chi2/(N*(N-1)))).
        double mean_residual = 0.0;
        int live = 0;
        for (uint32_t i : selected) {
            if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
                continue;
            }
            long double r = 0.0L;
            if (extras != nullptr && extras->prefit_residual_seconds != nullptr) {
                r = extras->prefit_residual_seconds[i];
            } else if (extras != nullptr && extras->residual_seconds != nullptr) {
                r = extras->residual_seconds[i];
            } else if (dataset->residual_seconds != nullptr) {
                r = static_cast<long double>(dataset->residual_seconds[i]);
            }
            mean_residual += static_cast<double>(r);
            ++live;
        }
        if (live > 0) {
            mean_residual /= static_cast<double>(live);
        }
        double chi2 = 0.0;
        if (live > 0) {
            for (uint32_t i : selected) {
                if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
                    continue;
                }
                long double r = 0.0L;
                if (extras != nullptr && extras->prefit_residual_seconds != nullptr) {
                    r = extras->prefit_residual_seconds[i];
                } else if (extras != nullptr && extras->residual_seconds != nullptr) {
                    r = extras->residual_seconds[i];
                } else if (dataset->residual_seconds != nullptr) {
                    r = static_cast<long double>(dataset->residual_seconds[i]);
                }
                const double delta = static_cast<double>(r) - mean_residual;
                chi2 += delta * delta;
            }
        }
        double toa_err_us = 0.0;
        if (nav == 1 || live < 2) {
            if (extras != nullptr && extras->error_us != nullptr) {
                toa_err_us = extras->error_us[closest];
            } else if (dataset->error_seconds != nullptr) {
                toa_err_us = dataset->error_seconds[closest] * 1.0e6;
            }
        } else {
            const double offset_e = std::sqrt(
                chi2 / (static_cast<double>(live) * static_cast<double>(live - 1)));
            toa_err_us = offset_e * 1.0e6;
        }
        const double freq =
            dataset->freq_mhz != nullptr ? dataset->freq_mhz[closest] : 0.0;
        const char* site =
            (dataset->sites != nullptr && dataset->sites[closest] != nullptr)
                ? dataset->sites[closest]
                : "";
        const int nfit = nav == 1 ? 1 : nav + 1;
        std::fprintf(out,
                     "avpt %.8f %.17Lf %.5f %s -av 1 -nfit %d",
                     freq,
                     centre,
                     toa_err_us,
                     site,
                     nfit);
        for (const std::string& flag_id : opts.add_flags) {
            const std::string value = flag_value_of(extras, selected.front(), flag_id);
            std::fprintf(out, " %s %s ", flag_id.c_str(), value.c_str());
        }
        if (opts.add_text_set) {
            std::fprintf(out, " %s ", opts.add_text.c_str());
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
    return 0;
}

const pham_plugin_v1 kAverageDataPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "averageData",
    "1.0.0",
    "average TOAs into avpts.tim (-t/-autoblock/-blockInterval)",
    run_average_data,
    nullptr,
};

} // namespace

const pham_plugin_v1& average_data_descriptor() { return kAverageDataPlugin; }

} // namespace phametron::plugin_builtins
