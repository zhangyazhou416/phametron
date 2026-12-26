// TEMPO2 averageData plugin — parses the reference CLI options, builds the
// stride blocks with the reference loop quirks, and delegates each stride to
// the host average_data_stride service (fit/average_data.cpp implements the
// per-stride par/tim re-read, short.tim, re-epoch, offset/F0 fit, pseudo-TOA
// iteration and stride diagnostics).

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
    std::string par_path;
    std::string tim_path;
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
            opts.add_flags.emplace_back(value);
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
            if (!(stream >> block.mjd1 >> block.mjd2)) {
                continue;
            }
            std::string third;
            std::string fourth;
            if (stream >> third) {
                block.par_path = third;
            }
            if (stream >> fourth) {
                block.tim_path = fourth;
            }
            blocks.push_back(std::move(block));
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
                blocks.push_back({ start, sats[i - 1] + 0.1, "", "" });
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
        blocks.push_back({ mjd1[i], mjd2[i], "", "" });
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
    if (host == nullptr || host->average_data_stride == nullptr) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "averageData: host has no averageData service");
        }
        return 3;
    }
    const std::string path = output_path(output_dir, "avpts.tim");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 3;
    }
    std::fprintf(out, "FORMAT 1\n");
    const char* dir = output_dir != nullptr && output_dir[0] != '\0' ? output_dir : ".";

    std::vector<const char*> flag_ptrs;
    for (const std::string& flag : opts.add_flags) {
        flag_ptrs.push_back(flag.c_str());
    }
    for (std::size_t block_index = 0; block_index < blocks.size(); ++block_index) {
        const Block& block = blocks[block_index];
        pham_average_data_request_v1 request{};
        request.struct_size = static_cast<uint32_t>(sizeof(pham_average_data_request_v1));
        request.stride_index = static_cast<uint32_t>(block_index);
        request.n_add_flags = static_cast<uint32_t>(opts.add_flags.size());
        request.fit_f0 = opts.fit_f0 ? 1 : 0;
        request.mjd1 = block.mjd1;
        request.mjd2 = block.mjd2;
        request.par_path = block.par_path.empty() ? nullptr : block.par_path.c_str();
        request.tim_path = block.tim_path.empty() ? nullptr : block.tim_path.c_str();
        request.output_dir = dir;
        request.add_flags = flag_ptrs.empty() ? nullptr : flag_ptrs.data();
        std::vector<char> flag_buffer(opts.add_flags.size() * 64, '\0');
        request.flag_values = flag_buffer.empty() ? nullptr : flag_buffer.data();
        request.flag_value_stride = 64;

        pham_average_data_result_v1 result{};
        result.struct_size = static_cast<uint32_t>(sizeof(pham_average_data_result_v1));
        if (host->average_data_stride(host->average_data_user_data, &request, &result)
            == 0) {
            std::fclose(out);
            if (host->log != nullptr) {
                char message[256];
                std::snprintf(message,
                              sizeof(message),
                              "averageData: stride %zu failed (mjd %.6f..%.6f)",
                              block_index,
                              block.mjd1,
                              block.mjd2);
                host->log(host->log_user_data, PHAM_PLUGIN_LOG_ERROR, message);
            }
            return 4;
        }
        result.site[sizeof(result.site) - 1] = '\0';
        std::fprintf(out,
                     "avpt %.8f %.17Lf %.5f %s -av 1 -nfit %u",
                     result.freq_mhz,
                     result.sat_mjd,
                     result.error_us,
                     result.site,
                     result.nfit);
        for (std::size_t j = 0; j < opts.add_flags.size(); ++j) {
            const char* value =
                flag_buffer.empty() ? "unknown" : flag_buffer.data() + j * 64;
            std::fprintf(out,
                         " %s %s ",
                         opts.add_flags[j].c_str(),
                         value != nullptr && value[0] != '\0' ? value : "unknown");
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
    "average TOAs into avpts.tim (-t/-autoblock/-blockInterval; full per-stride "
    "re-read/re-epoch/offset fit)",
    run_average_data,
    nullptr,
};

} // namespace

const pham_plugin_v1& average_data_descriptor() { return kAverageDataPlugin; }

} // namespace phametron::plugin_builtins
