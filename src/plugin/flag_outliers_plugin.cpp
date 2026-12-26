// TEMPO2 flagOutliers output plugin, ported to the pure-C plugin ABI.
//
// Uses the extended snapshot (residuals, errors, TempoNest signals, flags),
// the host refit callback (temporary delete + refit pre-stage) and the
// tim-flag writer. Options and the detection/cap workflow follow
// plugin/flagOutliers_plug.C.

#include "builtin_plugins.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

struct Config {
    double sigma_threshold = 10.0;
    std::string output_tim = "flagOutliers.tim";
    std::string flag_id = "-distrust";
    std::string flag_value = "outlier";
    bool subtract_red = true;
    bool subtract_dm = true;
    bool subtract_chrom = true;
    bool subtract_group = true;
    bool median_center = true;
    bool temp_delete_refit = true;
    double prefit_max_delete_frac = 0.10;
    bool verbose = false;
};

struct Stats {
    long total_obs = 0;
    long active_obs = 0;
    long skipped_sigma = 0;
    long valid_for_center = 0;
    long outliers = 0;
    double z_median = 0.0;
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

bool iequals(const char* a, const char* b)
{
    if (a == nullptr || b == nullptr) {
        return a == b;
    }
    while (*a != '\0' && *b != '\0') {
        if (std::tolower(static_cast<unsigned char>(*a))
            != std::tolower(static_cast<unsigned char>(*b))) {
            return false;
        }
        ++a;
        ++b;
    }
    return *a == *b;
}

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

void print_usage()
{
    std::printf("flagOutliers output plugin options:\n");
    std::printf("  -sigma <value>       Outlier threshold in sigma units (default 10)\n");
    std::printf(
        "  -out <filename>      Output tim filename (default flagOutliers.tim)\n");
    std::printf("  -flagID <name>       Flag key to set (default -distrust)\n");
    std::printf("  -flagVal <value>     Flag value to set (default outlier)\n");
    std::printf("  -noTNRed             Do not subtract TNRedSignal\n");
    std::printf("  -noTNDM              Do not subtract TNDMSignal\n");
    std::printf("  -noTNChrom           Do not subtract TNChromSignal\n");
    std::printf("  -noTNGroup           Do not subtract TNGroupSignal\n");
    std::printf("  -noMedianCenter      Do not subtract global median of normalized "
                "residuals\n");
    std::printf("  -tempDeleteRefit     Enable temporary delete+refit pre-stage "
                "(default on)\n");
    std::printf("  -noTempDeleteRefit   Disable temporary delete+refit pre-stage\n");
    std::printf("  -prefitMaxDeleteFrac Max fraction deleted in pre-stage (default "
                "0.10)\n");
    std::printf("  -verbose             Print per-outlier details\n");
    std::printf("  -h / -help           Show this help\n");
}

int parse_args(const pham_host_v1* host, Config& cfg)
{
    const int argc = host != nullptr ? host->argc : 0;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        auto next = [&](const char*) -> const char* {
            if (i + 1 >= argc || host->argv[i + 1] == nullptr) {
                return nullptr;
            }
            return host->argv[++i];
        };
        if (iequals(arg, "-sigma")) {
            const char* value = next(arg);
            if (value == nullptr) {
                return -1;
            }
            cfg.sigma_threshold = std::atof(value);
        } else if (iequals(arg, "-out")) {
            const char* value = next(arg);
            if (value == nullptr) {
                return -1;
            }
            cfg.output_tim = value;
        } else if (iequals(arg, "-flagID")) {
            const char* value = next(arg);
            if (value == nullptr) {
                return -1;
            }
            cfg.flag_id = value;
        } else if (iequals(arg, "-flagVal")) {
            const char* value = next(arg);
            if (value == nullptr) {
                return -1;
            }
            cfg.flag_value = value;
        } else if (iequals(arg, "-noTNRed")) {
            cfg.subtract_red = false;
        } else if (iequals(arg, "-noTNDM")) {
            cfg.subtract_dm = false;
        } else if (iequals(arg, "-noTNChrom")) {
            cfg.subtract_chrom = false;
        } else if (iequals(arg, "-noTNGroup")) {
            cfg.subtract_group = false;
        } else if (iequals(arg, "-noMedianCenter")) {
            cfg.median_center = false;
        } else if (iequals(arg, "-tempDeleteRefit")) {
            cfg.temp_delete_refit = true;
        } else if (iequals(arg, "-noTempDeleteRefit")) {
            cfg.temp_delete_refit = false;
        } else if (iequals(arg, "-prefitMaxDeleteFrac")) {
            const char* value = next(arg);
            if (value == nullptr) {
                return -1;
            }
            cfg.prefit_max_delete_frac = std::atof(value);
        } else if (iequals(arg, "-verbose")) {
            cfg.verbose = true;
        } else if (iequals(arg, "-h") || iequals(arg, "-help")) {
            print_usage();
            return 1;
        }
    }
    if (!std::isfinite(cfg.sigma_threshold) || cfg.sigma_threshold <= 0.0) {
        return -1;
    }
    if (!std::isfinite(cfg.prefit_max_delete_frac) || cfg.prefit_max_delete_frac < 0.0
        || cfg.prefit_max_delete_frac > 1.0) {
        return -1;
    }
    if (cfg.flag_id.empty() || cfg.flag_value.empty()) {
        return -1;
    }
    return 0;
}

double median_of(std::vector<double> values)
{
    if (values.empty()) {
        return 0.0;
    }
    std::sort(values.begin(), values.end());
    if ((values.size() % 2) == 1) {
        return values[values.size() / 2];
    }
    return 0.5 * (values[values.size() / 2 - 1] + values[values.size() / 2]);
}

double corrected_residual(const pham_dataset_v1* dataset,
                          const pham_toa_extras_v1* extras,
                          uint32_t i,
                          const Config& cfg)
{
    long double residual = 0.0L;
    if (extras != nullptr && extras->residual_seconds != nullptr) {
        residual = extras->residual_seconds[i];
    } else if (dataset->residual_seconds != nullptr) {
        residual = static_cast<long double>(dataset->residual_seconds[i]);
    }
    double value = static_cast<double>(residual);
    if (cfg.subtract_red && extras != nullptr && extras->tn_red_signal != nullptr) {
        value -= extras->tn_red_signal[i];
    }
    if (cfg.subtract_dm && extras != nullptr && extras->tn_dm_signal != nullptr) {
        value -= extras->tn_dm_signal[i];
    }
    if (cfg.subtract_chrom && extras != nullptr && extras->tn_chrom_signal != nullptr) {
        value -= extras->tn_chrom_signal[i];
    }
    // The group realisation is folded into TNRedSignal by Phametron's
    // TempoNest update path; no separate TNGroupSignal array exists.
    (void)cfg.subtract_group;
    return value;
}

double
white_sigma(const pham_dataset_v1* dataset, const pham_toa_extras_v1* extras, uint32_t i)
{
    if (extras != nullptr && extras->error_seconds != nullptr) {
        return extras->error_seconds[i];
    }
    if (dataset->error_seconds != nullptr) {
        return dataset->error_seconds[i];
    }
    return 0.0;
}

bool deleted_at(const pham_dataset_v1* dataset, uint32_t i)
{
    return dataset->deleted != nullptr && dataset->deleted[i] != 0;
}

void detect_outliers(const pham_dataset_v1* dataset,
                     const pham_toa_extras_v1* extras,
                     const Config& cfg,
                     std::vector<uint8_t>& mask,
                     Stats& stats,
                     std::vector<double>* abs_centered_z)
{
    const uint32_t n = dataset->n_toas;
    stats = Stats{};
    std::vector<double> raw_z;
    raw_z.reserve(n);
    for (uint32_t i = 0; i < n; ++i) {
        mask[i] = 0;
        if (abs_centered_z != nullptr) {
            (*abs_centered_z)[i] = -1.0;
        }
        ++stats.total_obs;
        if (deleted_at(dataset, i)) {
            continue;
        }
        const double sigma = white_sigma(dataset, extras, i);
        if (!std::isfinite(sigma) || sigma <= 0.0) {
            continue;
        }
        const double z = corrected_residual(dataset, extras, i, cfg) / sigma;
        if (!std::isfinite(z)) {
            continue;
        }
        raw_z.push_back(z);
    }
    const double z_median = cfg.median_center ? median_of(raw_z) : 0.0;
    for (uint32_t i = 0; i < n; ++i) {
        if (deleted_at(dataset, i)) {
            continue;
        }
        ++stats.active_obs;
        const double sigma = white_sigma(dataset, extras, i);
        if (!std::isfinite(sigma) || sigma <= 0.0) {
            ++stats.skipped_sigma;
            continue;
        }
        const double z = corrected_residual(dataset, extras, i, cfg) / sigma;
        if (!std::isfinite(z)) {
            ++stats.skipped_sigma;
            continue;
        }
        const double z_used = z - z_median;
        if (abs_centered_z != nullptr) {
            (*abs_centered_z)[i] = std::fabs(z_used);
        }
        if (std::fabs(z_used) > cfg.sigma_threshold) {
            mask[i] = 1;
            ++stats.outliers;
        }
    }
    stats.valid_for_center = static_cast<long>(raw_z.size());
    stats.z_median = z_median;
}

bool has_flag(const pham_toa_extras_v1* extras, uint32_t i, const std::string& flag_id)
{
    if (extras == nullptr || extras->flag_offsets == nullptr
        || extras->flag_names == nullptr) {
        return false;
    }
    for (uint32_t k = extras->flag_offsets[i]; k < extras->flag_offsets[i + 1]; ++k) {
        const char* name = extras->flag_names[k];
        if (name != nullptr && flag_id == name) {
            return true;
        }
    }
    return false;
}

int run_flag_outliers(const pham_host_v1* host,
                      const pham_dataset_v1* dataset,
                      const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    Config cfg;
    const int parse_status = parse_args(host, cfg);
    if (parse_status != 0) {
        if (parse_status > 0) {
            return 0;
        }
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "flagOutliers: invalid arguments");
        }
        return 2;
    }
    const uint32_t n = dataset->n_toas;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    std::vector<uint8_t> mask(n, 0);
    std::vector<double> abs_z(n, -1.0);
    Stats prelim;
    detect_outliers(dataset, extras, cfg, mask, prelim, &abs_z);

    long temp_deleted = 0;
    bool refit_performed = false;
    long prefit_delete_cap = 0;
    double effective_threshold = cfg.sigma_threshold;

    if (cfg.temp_delete_refit) {
        if (prelim.active_obs > 0) {
            prefit_delete_cap = static_cast<long>(std::floor(
                cfg.prefit_max_delete_frac * static_cast<double>(prelim.active_obs)));
            if (prefit_delete_cap < 0) {
                prefit_delete_cap = 0;
            }
        }
        if (prelim.outliers > prefit_delete_cap) {
            struct Scored {
                uint32_t index;
                double score;
            };
            std::vector<Scored> scored;
            for (uint32_t i = 0; i < n; ++i) {
                if (mask[i] != 0) {
                    scored.push_back({ i, abs_z[i] });
                }
            }
            std::sort(scored.begin(), scored.end(), [](const Scored& a, const Scored& b) {
                if (a.score != b.score) {
                    return a.score > b.score;
                }
                return a.index < b.index;
            });
            std::fill(mask.begin(), mask.end(), 0);
            if (prefit_delete_cap > static_cast<long>(scored.size())) {
                prefit_delete_cap = static_cast<long>(scored.size());
            }
            for (long k = 0; k < prefit_delete_cap; ++k) {
                mask[scored[static_cast<std::size_t>(k)].index] = 1;
            }
            if (prefit_delete_cap > 0) {
                effective_threshold =
                    scored[static_cast<std::size_t>(prefit_delete_cap - 1)].score;
            } else {
                effective_threshold = std::numeric_limits<double>::infinity();
            }
        }
        std::vector<int32_t> deleted_override(n, 0);
        for (uint32_t i = 0; i < n; ++i) {
            const bool original_deleted = deleted_at(dataset, i);
            if (!original_deleted && mask[i] != 0) {
                ++temp_deleted;
            }
            deleted_override[i] = (original_deleted || mask[i] != 0) ? 1 : 0;
        }
        if (temp_deleted > 0) {
            if (host == nullptr || host->refit == nullptr) {
                if (host != nullptr && host->log != nullptr) {
                    host->log(host->log_user_data,
                              PHAM_PLUGIN_LOG_ERROR,
                              "flagOutliers: host has no refit callback");
                }
                return 3;
            }
            if (host->refit(host->refit_user_data, deleted_override.data(), n) == 0) {
                if (host->log != nullptr) {
                    host->log(host->log_user_data,
                              PHAM_PLUGIN_LOG_ERROR,
                              "flagOutliers: temporary delete/refit failed");
                }
                return 4;
            }
            refit_performed = true;
            // The host refreshed the snapshot arrays in place.
            extras = extras_of(dataset);
        }
    }

    Stats final_stats;
    detect_outliers(dataset, extras, cfg, mask, final_stats, nullptr);
    const long outliers = final_stats.outliers;

    std::vector<std::optional<std::string>> flag_values(n);
    long added_flags = 0;
    long existing_flags = 0;
    for (uint32_t i = 0; i < n; ++i) {
        if (deleted_at(dataset, i) || mask[i] == 0) {
            continue;
        }
        if (has_flag(extras, i, cfg.flag_id)) {
            ++existing_flags;
            continue;
        }
        ++added_flags;
        flag_values[i] = cfg.flag_value;
        if (cfg.verbose) {
            const double corrected = corrected_residual(dataset, extras, i, cfg);
            const double sigma = white_sigma(dataset, extras, i);
            const double z_raw = corrected / sigma;
            const double z_used = z_raw - final_stats.z_median;
            long double sat = 0.0L;
            if (extras != nullptr && extras->sat_mjd != nullptr) {
                sat = extras->sat_mjd[i];
            } else if (dataset->sat_mjd != nullptr) {
                sat = static_cast<long double>(dataset->sat_mjd[i]);
            }
            std::printf("Outlier: psr=%s iobs=%u sat=%.15Lf z_raw=%g z_centered=%g "
                        "z_med=%g resid=%g sigma=%g\n",
                        dataset->pulsar_name != nullptr ? dataset->pulsar_name : "",
                        i,
                        sat,
                        z_raw,
                        z_used,
                        final_stats.z_median,
                        corrected,
                        sigma);
        }
    }

    std::string filename = cfg.output_tim;
    if (host != nullptr && host->batch_count > 1 && dataset->pulsar_name != nullptr) {
        filename += "_";
        filename += dataset->pulsar_name;
    }
    std::vector<const char*> value_ptrs(n, nullptr);
    for (uint32_t i = 0; i < n; ++i) {
        if (flag_values[i].has_value()) {
            value_ptrs[i] = flag_values[i]->c_str();
        }
    }
    if (host == nullptr || host->write_tim_with_flag == nullptr) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "flagOutliers: host has no tim writer callback");
        }
        return 5;
    }
    const std::string path = output_path(output_dir, filename);
    if (host->write_tim_with_flag(host->tim_editor_user_data,
                                  path.c_str(),
                                  cfg.flag_id.c_str(),
                                  value_ptrs.empty() ? nullptr : value_ptrs.data(),
                                  nullptr)
        == 0) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "flagOutliers: failed to write output tim");
        }
        return 6;
    }

    std::printf("flagOutliers summary:\n");
    std::printf("  total observations: %ld\n", final_stats.total_obs);
    std::printf("  active observations: %ld\n", final_stats.active_obs);
    std::printf("  skipped (invalid sigma/z): %ld\n", final_stats.skipped_sigma);
    std::printf("  valid for centering: %ld\n", final_stats.valid_for_center);
    std::printf("  z-median subtracted: %.6g\n", final_stats.z_median);
    std::printf("  preliminary outliers: %ld\n", prelim.outliers);
    std::printf("  prefit max delete fraction: %.3f\n", cfg.prefit_max_delete_frac);
    std::printf("  prefit delete cap: %ld\n", prefit_delete_cap);
    if (std::isfinite(effective_threshold)) {
        std::printf("  effective prefit threshold: %.6g\n", effective_threshold);
    } else {
        std::printf("  effective prefit threshold: inf\n");
    }
    std::printf("  temp deleted for refit: %ld\n", temp_deleted);
    std::printf("  refit performed: %s\n", refit_performed ? "yes" : "no");
    std::printf("  outliers found: %ld\n", outliers);
    std::printf("  new flags added: %ld\n", added_flags);
    std::printf("  already flagged: %ld\n", existing_flags);
    std::printf("  output tim file: %s\n", filename.c_str());
    return 0;
}

const pham_plugin_v1 kFlagOutliersPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "flagOutliers",
    "1.0.0",
    "flag residual outliers in a new tim (TEMPO2 flagOutliers format)",
    run_flag_outliers,
    nullptr,
};

} // namespace

const pham_plugin_v1& flag_outliers_descriptor() { return kFlagOutliersPlugin; }

} // namespace phametron::plugin_builtins
