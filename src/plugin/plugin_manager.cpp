// Runtime analysis-plugin manager — see plugin_manager.hpp and
// plugin/plugin_api.h.

#include "phametron/plugin/plugin_manager.hpp"

#include "builtin_plugins.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/core/runtime_data.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#if defined(_WIN32)
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace phametron {

namespace {

std::string join_output_path(const char* output_dir, const char* filename)
{
    std::string dir = (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    if (dir.back() != '/' && dir.back() != '\\') {
        dir.push_back('/');
    }
    dir += filename;
    return dir;
}

// --- built-in analysis plugins ---------------------------------------------
//
// Built-ins use the exact same pham_plugin_v1 descriptor/callback shape as a
// shared-library plugin, so the host has one execution path and tests exercise
// both layers identically.

int builtin_residuals_csv(const pham_host_v1*,
                          const pham_dataset_v1* dataset,
                          const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    const std::string path = join_output_path(output_dir, "residuals.csv");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 2;
    }
    std::fprintf(
        out,
        "sat_mjd,bat_mjd,residual_seconds,error_seconds,freq_mhz,deleted,site\n");
    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const double sat = dataset->sat_mjd != nullptr ? dataset->sat_mjd[i] : 0.0;
        const double bat = dataset->bat_mjd != nullptr ? dataset->bat_mjd[i] : 0.0;
        const double residual =
            dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
        const double error =
            dataset->error_seconds != nullptr ? dataset->error_seconds[i] : 0.0;
        const double freq = dataset->freq_mhz != nullptr ? dataset->freq_mhz[i] : 0.0;
        const int deleted = dataset->deleted != nullptr ? dataset->deleted[i] : 0;
        const char* site = (dataset->sites != nullptr && dataset->sites[i] != nullptr)
                               ? dataset->sites[i]
                               : "";
        std::fprintf(out,
                     "%.12g,%.12g,%.15g,%.15g,%.12g,%d,%s\n",
                     sat,
                     bat,
                     residual,
                     error,
                     freq,
                     deleted,
                     site);
    }
    std::fclose(out);
    return 0;
}

int builtin_residual_stats(const pham_host_v1*,
                           const pham_dataset_v1* dataset,
                           const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    std::size_t used = 0;
    double sum = 0.0;
    for (uint32_t i = 0; i < dataset->n_toas; ++i) {
        const int deleted = dataset->deleted != nullptr ? dataset->deleted[i] : 0;
        if (deleted != 0) {
            continue;
        }
        const double residual =
            dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
        sum += residual * 1.0e6; // microseconds
        ++used;
    }
    const double mean = used > 0 ? sum / static_cast<double>(used) : 0.0;
    double sum_sq = 0.0;
    if (used > 0) {
        for (uint32_t i = 0; i < dataset->n_toas; ++i) {
            const int deleted = dataset->deleted != nullptr ? dataset->deleted[i] : 0;
            if (deleted != 0) {
                continue;
            }
            const double residual =
                dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
            const double delta = residual * 1.0e6 - mean;
            sum_sq += delta * delta;
        }
    }
    const double rms = used > 0 ? std::sqrt(sum_sq / static_cast<double>(used)) : 0.0;
    const std::string path = join_output_path(output_dir, "residual_stats.json");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        return 2;
    }
    const char* name = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    std::fprintf(out,
                 "{\n"
                 "  \"pulsar\": \"%s\",\n"
                 "  \"n_toas\": %u,\n"
                 "  \"n_used\": %zu,\n"
                 "  \"mean_us\": %.12g,\n"
                 "  \"rms_us\": %.12g\n"
                 "}\n",
                 name,
                 dataset->n_toas,
                 used,
                 mean,
                 rms);
    std::fclose(out);
    return 0;
}

const pham_plugin_v1 kResidualsCsvPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "residuals_csv",
    "1.0.0",
    "write residuals.csv (SAT/BAT/residual/error/freq/deleted/site)",
    builtin_residuals_csv,
    nullptr,
};

const pham_plugin_v1 kResidualStatsPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "residual_stats",
    "1.0.0",
    "write residual_stats.json (non-deleted count/mean/rms in microseconds)",
    builtin_residual_stats,
    nullptr,
};

void plugin_log_bridge(void*, int level, const char* message)
{
    if (message == nullptr) {
        return;
    }
    log::Level mapped = log::Level::Info;
    switch (level) {
    case PHAM_PLUGIN_LOG_DEBUG:
        mapped = log::Level::Debug;
        break;
    case PHAM_PLUGIN_LOG_INFO:
        mapped = log::Level::Info;
        break;
    case PHAM_PLUGIN_LOG_WARN:
        mapped = log::Level::Warn;
        break;
    case PHAM_PLUGIN_LOG_ERROR:
        mapped = log::Level::Error;
        break;
    default:
        mapped = log::Level::Info;
        break;
    }
    log::write("plugin", mapped, message);
}

bool is_plugin_library(const std::string& filename)
{
#if defined(_WIN32)
    const std::string suffix = ".dll";
    return filename.size() > suffix.size()
           && filename.compare(filename.size() - suffix.size(), suffix.size(), suffix)
                  == 0;
#elif defined(__APPLE__)
    const std::string suffix = ".dylib";
    return filename.size() > suffix.size()
           && filename.compare(filename.size() - suffix.size(), suffix.size(), suffix)
                  == 0;
#else
    if (filename.size() > 3 && filename.compare(filename.size() - 3, 3, ".so") == 0) {
        return true;
    }
    return filename.find(".so.") != std::string::npos;
#endif
}

void* open_library(const std::string& path, std::string& error)
{
#if defined(_WIN32)
    HMODULE handle = LoadLibraryA(path.c_str());
    if (handle == nullptr) {
        error = "LoadLibrary failed";
    }
    return static_cast<void*>(handle);
#else
    dlerror();
    void* handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (handle == nullptr) {
        const char* message = dlerror();
        error = message != nullptr ? message : "dlopen failed";
    }
    return handle;
#endif
}

void* lookup_symbol(void* handle, const char* symbol, std::string& error)
{
#if defined(_WIN32)
    FARPROC address = GetProcAddress(static_cast<HMODULE>(handle), symbol);
    if (address == nullptr) {
        error = "symbol not found";
    }
    return reinterpret_cast<void*>(address);
#else
    dlerror();
    void* address = dlsym(handle, symbol);
    if (address == nullptr) {
        const char* message = dlerror();
        error = message != nullptr ? message : "symbol not found";
    }
    return address;
#endif
}

void close_library(void* handle)
{
    if (handle == nullptr) {
        return;
    }
#if defined(_WIN32)
    FreeLibrary(static_cast<HMODULE>(handle));
#else
    dlclose(handle);
#endif
}

std::string safe_string(const char* value)
{
    return value != nullptr ? std::string(value) : std::string();
}

struct DatasetViewStorage {
    std::vector<const char*> site_ptrs;
    std::vector<const char*> archive_ptrs;
    std::vector<const char*> flag_name_ptrs;
    std::vector<const char*> flag_value_ptrs;
    std::vector<const char*> clock_corrects_ptrs;
    std::vector<const char*> fit_label_ptrs;
    pham_toa_extras_v1 extras{};
    pham_fit_info_v1 fit{};
};

int plugin_parameter_bridge(void* user_data, const char* name, pham_parameter_v1* out)
{
    if (user_data == nullptr || name == nullptr || out == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->get_parameter) {
        return 0;
    }
    PluginParameter parameter;
    if (!dataset->get_parameter(name, parameter)) {
        return 0;
    }
    out->value = parameter.value;
    out->uncertainty = parameter.uncertainty;
    out->is_set = parameter.is_set ? 1 : 0;
    out->fit_flag = parameter.fit_flag;
    return 1;
}

void plugin_pulsar_state_bridge(void* user_data, double position[3], double velocity[3])
{
    for (int k = 0; k < 3; ++k) {
        position[k] = 0.0;
        velocity[k] = 0.0;
    }
    if (user_data == nullptr) {
        return;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (dataset->get_pulsar_state) {
        dataset->get_pulsar_state(position, velocity);
    }
}

int plugin_derivative_bridge(void* user_data,
                             uint32_t toa_index,
                             const char* name,
                             double* value)
{
    if (user_data == nullptr || name == nullptr || value == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->get_derivative) {
        return 0;
    }
    return dataset->get_derivative(toa_index, name, *value) ? 1 : 0;
}

int plugin_write_tim_bridge(void* user_data,
                            const char* path,
                            const char* flag_name,
                            const char* const* flag_values,
                            const char* remove_flag)
{
    if (user_data == nullptr || path == nullptr || flag_name == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->write_tim_with_flag) {
        return 0;
    }
    std::vector<std::optional<std::string>> values(dataset->sat_mjd.size());
    if (flag_values != nullptr) {
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (flag_values[i] != nullptr) {
                values[i] = std::string(flag_values[i]);
            }
        }
    }
    return dataset->write_tim_with_flag(path,
                                        flag_name,
                                        values,
                                        remove_flag != nullptr ? std::string(remove_flag)
                                                               : std::string())
               ? 1
               : 0;
}

int plugin_set_parameter_value_bridge(void* user_data, const char* name, double value)
{
    if (user_data == nullptr || name == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    return dataset->set_parameter_value && dataset->set_parameter_value(name, value) ? 1
                                                                                     : 0;
}

int plugin_set_parameter_fitted_bridge(void* user_data, const char* name, int32_t fitted)
{
    if (user_data == nullptr || name == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    return dataset->set_parameter_fitted
                   && dataset->set_parameter_fitted(name, fitted != 0)
               ? 1
               : 0;
}

int plugin_set_weighted_fit_bridge(void* user_data, int32_t weighted)
{
    if (user_data == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    return dataset->set_weighted_fit && dataset->set_weighted_fit(weighted != 0) ? 1 : 0;
}

int plugin_scale_toa_errors_bridge(void* user_data, double factor)
{
    if (user_data == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    return dataset->scale_toa_errors && dataset->scale_toa_errors(factor) ? 1 : 0;
}

int plugin_recompute_residuals_bridge(void* user_data,
                                      const int32_t* deleted_override,
                                      uint32_t n_toas)
{
    if (user_data == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    return dataset->recompute_residuals
                   && dataset->recompute_residuals(deleted_override, n_toas)
               ? 1
               : 0;
}

void plugin_get_source_paths_bridge(void* user_data,
                                    const char** par_path,
                                    const char** tim_path)
{
    if (par_path != nullptr) {
        *par_path = nullptr;
    }
    if (tim_path != nullptr) {
        *tim_path = nullptr;
    }
    if (user_data == nullptr) {
        return;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (dataset->get_source_paths) {
        dataset->get_source_paths(par_path, tim_path);
    }
}

int plugin_dm_bridge(void* user_data,
                     const pham_dm_request_v1* request,
                     pham_dm_result_v1* result)
{
    if (user_data == nullptr || request == nullptr || result == nullptr
        || request->struct_size < sizeof(pham_dm_request_v1)) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->apply_dm_stride) {
        return 0;
    }
    PluginDmRequest converted;
    converted.mjd1 = request->mjd1;
    converted.mjd2 = request->mjd2;
    converted.fit_f0 = request->fit_f0 != 0;
    converted.stride_index = static_cast<int>(request->stride_index);
    converted.par_path = request->par_path != nullptr ? request->par_path : "";
    converted.tim_path = request->tim_path != nullptr ? request->tim_path : "";
    PluginDmResult out;
    if (!dataset->apply_dm_stride(converted, out)) {
        return 0;
    }
    result->struct_size = static_cast<uint32_t>(sizeof(pham_dm_result_v1));
    result->nfit = out.nfit;
    result->epoch_mjd = out.epoch_mjd;
    result->dm = out.dm;
    result->dm_error = out.dm_error;
    return 1;
}

int plugin_stridefit_bridge(void* user_data, const pham_stridefit_request_v1* request)
{
    if (user_data == nullptr || request == nullptr
        || request->struct_size < sizeof(pham_stridefit_request_v1)) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->apply_stridefit) {
        return 0;
    }
    PluginStrideFitRequest converted;
    converted.start = request->start;
    converted.end = request->end;
    converted.dt = request->dt;
    converted.width = request->width;
    converted.delta = request->delta != 0;
    converted.delta_correct_epoch = request->delta_correct_epoch != 0;
    converted.write_pars = request->write_pars != 0;
    converted.par_path = request->par_path != nullptr ? request->par_path : "";
    converted.tim_path = request->tim_path != nullptr ? request->tim_path : "";
    converted.output_dir = request->output_dir != nullptr ? request->output_dir : ".";
    for (uint32_t i = 0; i < request->n_params; ++i) {
        converted.params.emplace_back(request->params != nullptr
                                              && request->params[i] != nullptr
                                          ? request->params[i]
                                          : "");
    }
    return dataset->apply_stridefit(converted) ? 1 : 0;
}

int plugin_average_data_bridge(void* user_data,
                               const pham_average_data_request_v1* request,
                               pham_average_data_result_v1* result)
{
    if (user_data == nullptr || request == nullptr || result == nullptr
        || request->struct_size < sizeof(pham_average_data_request_v1)) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->average_data_stride) {
        return 0;
    }
    PluginAverageDataRequest converted;
    converted.mjd1 = request->mjd1;
    converted.mjd2 = request->mjd2;
    converted.fit_f0 = request->fit_f0 != 0;
    converted.stride_index = static_cast<int>(request->stride_index);
    converted.par_path = request->par_path != nullptr ? request->par_path : "";
    converted.tim_path = request->tim_path != nullptr ? request->tim_path : "";
    converted.output_dir = request->output_dir != nullptr ? request->output_dir : ".";
    for (uint32_t i = 0; i < request->n_add_flags; ++i) {
        if (request->add_flags != nullptr && request->add_flags[i] != nullptr) {
            converted.add_flags.emplace_back(request->add_flags[i]);
        } else {
            converted.add_flags.emplace_back();
        }
    }
    PluginAverageDataResult out;
    if (!dataset->average_data_stride(converted, out)) {
        return 0;
    }
    result->struct_size = static_cast<uint32_t>(sizeof(pham_average_data_result_v1));
    result->nfit = out.nfit;
    result->sat_mjd = out.sat_mjd;
    result->freq_mhz = out.freq_mhz;
    result->error_us = out.error_us;
    std::memset(result->site, 0, sizeof(result->site));
    std::strncpy(result->site, out.site.c_str(), sizeof(result->site) - 1);
    if (request->flag_values != nullptr && request->flag_value_stride > 0) {
        for (uint32_t i = 0; i < request->n_add_flags; ++i) {
            const std::string value =
                i < out.flag_values.size() ? out.flag_values[i] : std::string("unknown");
            char* target = request->flag_values
                           + static_cast<std::size_t>(i) * request->flag_value_stride;
            const std::size_t copy_len =
                std::min<std::size_t>(value.size(), request->flag_value_stride - 1);
            std::memcpy(target, value.data(), copy_len);
            target[copy_len] = '\0';
        }
    }
    return 1;
}

int plugin_write_tim_edited_bridge(void* user_data,
                                   const char* path,
                                   const int32_t* deleted_override,
                                   uint32_t n_toas,
                                   const pham_tim_flag_edit_v1* edits,
                                   uint32_t n_edits,
                                   const char* const* remove_flags,
                                   uint32_t n_remove_flags)
{
    if (user_data == nullptr || path == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->write_tim_edited) {
        return 0;
    }
    const std::size_t n = dataset->sat_mjd.size();
    std::vector<int32_t> deleted;
    if (deleted_override != nullptr) {
        if (n_toas != n) {
            return 0;
        }
        deleted.assign(deleted_override, deleted_override + n_toas);
    }
    std::vector<PluginTimFlagEdit> converted;
    converted.reserve(n_edits);
    for (uint32_t e = 0; e < n_edits; ++e) {
        const pham_tim_flag_edit_v1& edit = edits[e];
        if (edit.struct_size < sizeof(pham_tim_flag_edit_v1)
            || edit.flag_name == nullptr) {
            return 0;
        }
        PluginTimFlagEdit out;
        out.flag_name = edit.flag_name;
        out.remove_existing = edit.remove_existing != 0;
        out.values.resize(n);
        if (edit.values != nullptr) {
            for (std::size_t i = 0; i < n; ++i) {
                if (edit.values[i] != nullptr) {
                    out.values[i] = std::string(edit.values[i]);
                }
            }
        }
        converted.push_back(std::move(out));
    }
    std::vector<std::string> remove;
    remove.reserve(n_remove_flags);
    for (uint32_t k = 0; k < n_remove_flags; ++k) {
        if (remove_flags != nullptr && remove_flags[k] != nullptr) {
            remove.emplace_back(remove_flags[k]);
        }
    }
    return dataset->write_tim_edited(path, deleted, converted, remove) ? 1 : 0;
}

struct RefitBridgeContext {
    PluginDataset* dataset = nullptr;
    DatasetViewStorage* storage = nullptr;
    pham_dataset_v1* view = nullptr;
};

void refresh_fit_view(const PluginDataset& dataset,
                      DatasetViewStorage& storage,
                      pham_dataset_v1* view)
{
    pham_fit_info_v1& fit = storage.fit;
    fit = pham_fit_info_v1{};
    storage.fit_label_ptrs.clear();
    const bool has_fit = dataset.fit.has_value();
    if (has_fit) {
        const PluginFitInfo& source = *dataset.fit;
        fit.struct_size = static_cast<uint32_t>(sizeof(pham_fit_info_v1));
        fit.n_params = source.n_params;
        fit.n_fit = source.n_fit;
        fit.n_free = source.n_free;
        fit.n_global = source.n_global;
        fit.chisq = source.chisq;
        const std::size_t np = source.n_params;
        if (np > 0 && source.covariance.size() == np * np) {
            fit.covariance = source.covariance.data();
        }
        if (np > 0 && source.labels.size() == np) {
            storage.fit_label_ptrs.reserve(np);
            for (const std::string& label : source.labels) {
                storage.fit_label_ptrs.push_back(label.c_str());
            }
            fit.labels = storage.fit_label_ptrs.data();
        }
    }
    if (view != nullptr) {
        view->fit = has_fit ? &fit : nullptr;
    }
}

int plugin_refit_bridge(void* user_data, const int32_t* deleted_override, uint32_t n_toas)
{
    if (user_data == nullptr) {
        return 0;
    }
    auto* context = static_cast<RefitBridgeContext*>(user_data);
    if (context->dataset == nullptr || !context->dataset->refit) {
        return 0;
    }
    if (!context->dataset->refit(deleted_override, n_toas)) {
        return 0;
    }
    if (context->storage != nullptr) {
        refresh_fit_view(*context->dataset, *context->storage, context->view);
    }
    return 1;
}

int plugin_write_par_bridge(void* user_data, const char* path)
{
    if (user_data == nullptr || path == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->write_par) {
        return 0;
    }
    return dataset->write_par(path) ? 1 : 0;
}

int plugin_auto_dm_bridge(void* user_data,
                          double dm_dt,
                          double cm_dt,
                          int32_t mode,
                          const char* output_par_path)
{
    if (user_data == nullptr || output_par_path == nullptr) {
        return 0;
    }
    const auto* dataset = static_cast<const PluginDataset*>(user_data);
    if (!dataset->apply_auto_dm) {
        return 0;
    }
    return dataset->apply_auto_dm(dm_dt, cm_dt, mode, output_par_path) ? 1 : 0;
}

pham_dataset_v1 make_dataset_view(const PluginDataset& dataset,
                                  DatasetViewStorage& storage)
{
    const std::size_t n = dataset.sat_mjd.size();

    storage.site_ptrs.clear();
    if (dataset.sites.size() == n) {
        storage.site_ptrs.reserve(n);
        for (const std::string& site : dataset.sites) {
            storage.site_ptrs.push_back(site.c_str());
        }
    }

    auto string_ptrs = [](const std::vector<std::string>& values,
                          std::vector<const char*>& out) -> const char* const* {
        out.clear();
        out.reserve(values.size());
        for (const std::string& value : values) {
            out.push_back(value.c_str());
        }
        return out.empty() ? nullptr : out.data();
    };

    pham_toa_extras_v1& extras = storage.extras;
    extras = pham_toa_extras_v1{};
    extras.struct_size = static_cast<uint32_t>(sizeof(pham_toa_extras_v1));
    extras.n_toas = static_cast<uint32_t>(n);

    if (dataset.archive.size() == n && n > 0) {
        extras.archive = string_ptrs(dataset.archive, storage.archive_ptrs);
    }
    if (dataset.flag_offsets.size() == n + 1 && !dataset.flag_names.empty()
        && dataset.flag_names.size() == dataset.flag_values.size()) {
        extras.flag_offsets = dataset.flag_offsets.data();
        extras.flag_names = string_ptrs(dataset.flag_names, storage.flag_name_ptrs);
        extras.flag_values = string_ptrs(dataset.flag_values, storage.flag_value_ptrs);
    }
    if (dataset.clock_step_offsets.size() == n + 1
        && dataset.clock_step_corrections.size() == dataset.clock_step_corrects_to.size()
        && !dataset.clock_step_corrections.empty()) {
        extras.clock_step_offsets = dataset.clock_step_offsets.data();
        extras.clock_step_corrections = dataset.clock_step_corrections.data();
        extras.clock_step_corrects_to =
            string_ptrs(dataset.clock_step_corrects_to, storage.clock_corrects_ptrs);
    }

    auto ptr_d = [n](const std::vector<double>& values) -> const double* {
        return values.size() == n && n > 0 ? values.data() : nullptr;
    };
    auto ptr_ld = [n](const std::vector<long double>& values) -> const long double* {
        return values.size() == n && n > 0 ? values.data() : nullptr;
    };
    auto ptr_vec3 = [n](const std::vector<double>& values) -> const double* {
        return values.size() == n * 3 && n > 0 ? values.data() : nullptr;
    };
    auto ptr_i64 = [n](const std::vector<int64_t>& values) -> const int64_t* {
        return values.size() == n && n > 0 ? values.data() : nullptr;
    };

    extras.sat_mjd = ptr_ld(dataset.sat_mjd_ld);
    extras.bat_mjd = ptr_ld(dataset.bat_mjd_ld);
    extras.bbat_mjd = ptr_ld(dataset.bbat_mjd_ld);
    extras.pet_mjd = ptr_ld(dataset.pet_mjd_ld);
    extras.torb_seconds = ptr_ld(dataset.torb_seconds_ld);
    extras.residual_seconds = ptr_ld(dataset.residual_seconds_ld);
    extras.prefit_residual_seconds = ptr_ld(dataset.prefit_residual_seconds_ld);
    extras.residualtn_seconds = ptr_ld(dataset.residualtn_seconds_ld);
    extras.phase_cycles = ptr_ld(dataset.phase_cycles);
    extras.tt_tb_correction_seconds = ptr_ld(dataset.tt_tb_correction_seconds_ld);
    extras.ut1_correction_seconds = ptr_ld(dataset.ut1_correction_seconds_ld);
    extras.roemer_seconds = ptr_ld(dataset.roemer_seconds_ld);
    extras.pulse_number = ptr_i64(dataset.pulse_number);

    extras.clock_correction_seconds = ptr_d(dataset.clock_correction_seconds);
    extras.error_seconds = ptr_d(dataset.error_seconds);
    extras.error_us = ptr_d(dataset.error_us);
    extras.freq_ssb_hz = ptr_d(dataset.freq_ssb_hz);
    extras.einstein_rate = ptr_d(dataset.einstein_rate);
    extras.shapiro_sun_seconds = ptr_d(dataset.shapiro_sun_seconds);
    extras.shapiro_planet_seconds =
        dataset.shapiro_planet_seconds.size() == n * 5 && n > 0
            ? dataset.shapiro_planet_seconds.data()
            : nullptr;
    extras.troposphere_seconds = ptr_d(dataset.troposphere_seconds);
    extras.tdis1_seconds = ptr_d(dataset.tdis1_seconds);
    extras.tdis2_seconds = ptr_d(dataset.tdis2_seconds);
    extras.spherical_solar_wind = ptr_d(dataset.spherical_solar_wind);
    extras.average_residual_seconds = ptr_d(dataset.average_residual_seconds);
    extras.average_error_seconds = ptr_d(dataset.average_error_seconds);

    extras.earth_ssb = ptr_vec3(dataset.earth_ssb);
    extras.earth_ssb_velocity = ptr_vec3(dataset.earth_ssb_velocity);
    extras.sun_ssb = ptr_vec3(dataset.sun_ssb);
    extras.sun_earth = ptr_vec3(dataset.sun_earth);
    extras.observatory_earth = ptr_vec3(dataset.observatory_earth);
    extras.site_velocity = ptr_vec3(dataset.site_velocity);
    extras.zenith = ptr_vec3(dataset.zenith);
    extras.psr_position = ptr_vec3(dataset.psr_position);

    extras.tn_red_signal = ptr_d(dataset.tn_red_signal);
    extras.tn_dm_signal = ptr_d(dataset.tn_dm_signal);
    extras.tn_chrom_signal = ptr_d(dataset.tn_chrom_signal);
    extras.swgp_signal = ptr_d(dataset.swgp_signal);
    extras.tn_white_signal = ptr_d(dataset.tn_white_signal);
    extras.tn_red_err = ptr_d(dataset.tn_red_err);
    extras.tn_dm_err = ptr_d(dataset.tn_dm_err);
    extras.tn_chrom_err = ptr_d(dataset.tn_chrom_err);
    extras.swgp_err = ptr_d(dataset.swgp_err);
    extras.tn_white_err = ptr_d(dataset.tn_white_err);

    refresh_fit_view(dataset, storage, nullptr);
    pham_fit_info_v1& fit = storage.fit;
    const bool has_fit = dataset.fit.has_value();

    pham_dataset_v1 view{};
    view.struct_size = static_cast<uint32_t>(sizeof(pham_dataset_v1));
    view.n_toas = static_cast<uint32_t>(n);
    view.pulsar_name = dataset.pulsar_name.c_str();
    view.sat_mjd = dataset.sat_mjd.data();
    view.bat_mjd = dataset.bat_mjd.size() == n ? dataset.bat_mjd.data() : nullptr;
    view.residual_seconds =
        dataset.residual_seconds.size() == n ? dataset.residual_seconds.data() : nullptr;
    view.error_seconds =
        dataset.error_seconds.size() == n ? dataset.error_seconds.data() : nullptr;
    view.freq_mhz = dataset.freq_mhz.size() == n ? dataset.freq_mhz.data() : nullptr;
    view.deleted = dataset.deleted.size() == n ? dataset.deleted.data() : nullptr;
    view.sites =
        storage.site_ptrs.size() == n && n > 0 ? storage.site_ptrs.data() : nullptr;
    view.extras = &extras;
    view.fit = has_fit ? &fit : nullptr;
    return view;
}

} // namespace

PluginManager::PluginManager()
{
    host_.struct_size = static_cast<uint32_t>(sizeof(pham_host_v1));
    host_.abi_version = PHAM_PLUGIN_ABI_VERSION;
    host_.log = &plugin_log_bridge;
    host_.log_user_data = nullptr;

    builtins_["residuals_csv"] = &kResidualsCsvPlugin;
    builtin_order_.push_back("residuals_csv");
    builtins_["residual_stats"] = &kResidualStatsPlugin;
    builtin_order_.push_back("residual_stats");
    builtins_["general2"] = &plugin_builtins::general2_descriptor();
    builtin_order_.push_back("general2");
    builtins_["exportres"] = &plugin_builtins::exportres_descriptor();
    builtin_order_.push_back("exportres");
    builtins_["matrix"] = &plugin_builtins::matrix_descriptor();
    builtin_order_.push_back("matrix");
    builtins_["add_pulseNumber"] = &plugin_builtins::add_pulse_number_descriptor();
    builtin_order_.push_back("add_pulseNumber");
    builtins_["storeTNDM"] = &plugin_builtins::store_tndm_descriptor();
    builtin_order_.push_back("storeTNDM");
    builtins_["flagOutliers"] = &plugin_builtins::flag_outliers_descriptor();
    builtin_order_.push_back("flagOutliers");
    builtins_["autoDM"] = &plugin_builtins::auto_dm_descriptor();
    builtin_order_.push_back("autoDM");
    builtins_["averageData"] = &plugin_builtins::average_data_descriptor();
    builtin_order_.push_back("averageData");
    builtins_["angle"] = &plugin_builtins::angle_descriptor();
    builtin_order_.push_back("angle");
    builtins_["fixData"] = &plugin_builtins::fix_data_descriptor();
    builtin_order_.push_back("fixData");
    builtins_["stridefit2"] = &plugin_builtins::stridefit2_descriptor();
    builtin_order_.push_back("stridefit2");
    builtins_["dm"] = &plugin_builtins::dm_descriptor();
    builtin_order_.push_back("dm");
    builtins_["simulDM"] = &plugin_builtins::simul_dm_descriptor();
    builtin_order_.push_back("simulDM");
    builtins_["grTemplate"] = &plugin_builtins::gr_template_descriptor();
    builtin_order_.push_back("grTemplate");
    builtins_["plotMany"] = &plugin_builtins::plot_many_descriptor();
    builtin_order_.push_back("plotMany");
    builtins_["plk"] = &plugin_builtins::plk_descriptor();
    builtin_order_.push_back("plk");
    builtins_["quickplot"] = &plugin_builtins::quickplot_descriptor();
    builtin_order_.push_back("quickplot");
    builtins_["splk"] = &plugin_builtins::splk_descriptor();
    builtin_order_.push_back("splk");

    for (const std::string& path : default_search_paths()) {
        add_search_path(path);
    }
}

PluginManager::~PluginManager()
{
    for (const std::string& name : dynamic_order_) {
        auto it = dynamic_.find(name);
        if (it == dynamic_.end()) {
            continue;
        }
        const LoadedPlugin& plugin = *it->second;
        if (plugin.descriptor != nullptr && plugin.descriptor->shutdown != nullptr) {
            try {
                plugin.descriptor->shutdown();
            } catch (...) {
                // Plugins must not throw across the boundary; swallow anyway.
            }
        }
        close_library(plugin.handle);
    }
    dynamic_.clear();
}

std::vector<std::string> PluginManager::default_search_paths()
{
    std::vector<std::string> paths;
    const char* env = std::getenv("PHAM_PLUGIN_PATH");
    if (env != nullptr && env[0] != '\0') {
#if defined(_WIN32)
        constexpr char separator = ';';
#else
        constexpr char separator = ':';
#endif
        std::istringstream stream(env);
        std::string entry;
        while (std::getline(stream, entry, separator)) {
            if (!entry.empty()) {
                paths.push_back(entry);
            }
        }
    }
    const std::string root = runtime_data_root();
    if (!root.empty()) {
        paths.push_back(root + "/plugins");
    }
    return paths;
}

void PluginManager::add_search_path(const std::string& directory)
{
    if (directory.empty()) {
        return;
    }
    if (std::find(search_paths_.begin(), search_paths_.end(), directory)
        == search_paths_.end()) {
        search_paths_.push_back(directory);
    }
}

const pham_plugin_v1* PluginManager::load_library(const std::string& path,
                                                  bool explicit_request)
{
    std::string error;
    void* handle = open_library(path, error);
    if (handle == nullptr) {
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState, "cannot load plugin '{}': {}", path, error);
        }
        PHAMETRON_LOG_DEBUG("plugin", "skip '{}': {}", path, error);
        return nullptr;
    }

    void* symbol = lookup_symbol(handle, PHAM_PLUGIN_ENTRY_SYMBOL, error);
    if (symbol == nullptr) {
        close_library(handle);
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState,
                            "plugin '{}' has no {} symbol: {}",
                            path,
                            PHAM_PLUGIN_ENTRY_SYMBOL,
                            error);
        }
        PHAMETRON_LOG_DEBUG("plugin",
                            "skip '{}': no {} symbol",
                            path,
                            PHAM_PLUGIN_ENTRY_SYMBOL);
        return nullptr;
    }

    const auto entry = reinterpret_cast<pham_plugin_entry_v1_fn>(symbol);
    const pham_plugin_v1* descriptor = nullptr;
    try {
        descriptor = entry(PHAM_PLUGIN_ABI_VERSION);
    } catch (...) {
        descriptor = nullptr;
    }
    if (descriptor == nullptr) {
        close_library(handle);
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState,
                            "plugin '{}' rejected host ABI version {}",
                            path,
                            PHAM_PLUGIN_ABI_VERSION);
        }
        PHAMETRON_LOG_WARN("plugin",
                           "skipping '{}': plugin rejected host ABI version {}",
                           path,
                           PHAM_PLUGIN_ABI_VERSION);
        return nullptr;
    }
    if (descriptor->abi_version != PHAM_PLUGIN_ABI_VERSION
        || descriptor->struct_size < static_cast<uint32_t>(sizeof(pham_plugin_v1))) {
        // Copy the diagnostic fields before unloading: the descriptor lives in
        // the shared library and is unmapped by close_library.
        const uint32_t plugin_abi = descriptor->abi_version;
        const uint32_t plugin_struct_size = descriptor->struct_size;
        close_library(handle);
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState,
                            "plugin '{}' ABI mismatch (version={}, struct_size={})",
                            path,
                            plugin_abi,
                            plugin_struct_size);
        }
        PHAMETRON_LOG_WARN("plugin",
                           "skipping '{}': ABI mismatch (version={}, struct_size={})",
                           path,
                           plugin_abi,
                           plugin_struct_size);
        return nullptr;
    }
    if (descriptor->run_analysis == nullptr) {
        close_library(handle);
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState,
                            "plugin '{}' has no run_analysis callback",
                            path);
        }
        PHAMETRON_LOG_WARN("plugin", "skipping '{}': no run_analysis callback", path);
        return nullptr;
    }
    const std::string name = safe_string(descriptor->name);
    if (name.empty()) {
        close_library(handle);
        if (explicit_request) {
            PHAMETRON_THROW(InvalidState, "plugin '{}' has an empty name", path);
        }
        PHAMETRON_LOG_WARN("plugin", "skipping '{}': empty plugin name", path);
        return nullptr;
    }

    // Keep the handle alive in a temporary owner until registration decides
    // whether this plugin is kept; the map owns it on success.
    auto loaded = std::make_shared<LoadedPlugin>();
    loaded->handle = handle;
    loaded->descriptor = descriptor;
    loaded->path = path;

    if (builtins_.count(name) != 0) {
        PHAMETRON_LOG_WARN("plugin",
                           "skipping '{}': name '{}' conflicts with a built-in plugin",
                           path,
                           name);
        close_library(handle);
        return nullptr;
    }
    if (dynamic_.count(name) != 0) {
        PHAMETRON_LOG_WARN("plugin",
                           "skipping '{}': plugin '{}' is already loaded from '{}'",
                           path,
                           name,
                           dynamic_[name]->path);
        close_library(handle);
        return nullptr;
    }
    dynamic_[name] = loaded;
    dynamic_order_.push_back(name);
    PHAMETRON_LOG_DEBUG("plugin",
                        "loaded plugin '{}' {} from '{}'",
                        name,
                        safe_string(descriptor->version),
                        path);
    return descriptor;
}

void PluginManager::load_and_register(const std::string& path, bool explicit_request)
{
    (void)load_library(path, explicit_request);
}

void PluginManager::discover()
{
    std::error_code ec;
    for (const std::string& directory : search_paths_) {
        if (std::find(scanned_paths_.begin(), scanned_paths_.end(), directory)
            != scanned_paths_.end()) {
            continue;
        }
        scanned_paths_.push_back(directory);
        if (!std::filesystem::is_directory(directory, ec)) {
            continue;
        }
        std::vector<std::string> candidates;
        for (const auto& entry : std::filesystem::directory_iterator(directory, ec)) {
            if (ec) {
                break;
            }
            const std::string filename = entry.path().filename().string();
            if (filename.size() > 3
                && filename.compare(filename.size() - 3, 3, ".t2") == 0) {
                PHAMETRON_LOG_WARN(
                    "plugin",
                    "legacy TEMPO2 plugin '{}' is not supported by the pham C ABI "
                    "(see docs/DESIGN.md §16)",
                    entry.path().string());
                continue;
            }
            if (entry.is_regular_file(ec) && is_plugin_library(filename)) {
                candidates.push_back(entry.path().string());
            }
        }
        std::sort(candidates.begin(), candidates.end());
        for (const std::string& candidate : candidates) {
            load_library(candidate, false);
        }
    }
}

std::vector<PluginInfo> PluginManager::list() const
{
    std::vector<PluginInfo> infos;
    for (const std::string& name : builtin_order_) {
        const auto it = builtins_.find(name);
        if (it == builtins_.end()) {
            continue;
        }
        const pham_plugin_v1* descriptor = it->second;
        PluginInfo info;
        info.name = name;
        info.version = safe_string(descriptor->version);
        info.description = safe_string(descriptor->description);
        info.builtin = true;
        infos.push_back(std::move(info));
    }
    for (const std::string& name : dynamic_order_) {
        const auto it = dynamic_.find(name);
        if (it == dynamic_.end()) {
            continue;
        }
        const pham_plugin_v1* descriptor = it->second->descriptor;
        PluginInfo info;
        info.name = name;
        info.version = safe_string(descriptor->version);
        info.description = safe_string(descriptor->description);
        info.path = it->second->path;
        info.builtin = false;
        infos.push_back(std::move(info));
    }
    return infos;
}

bool PluginManager::has(const std::string& name) const
{
    return builtins_.count(name) != 0 || dynamic_.count(name) != 0;
}

void PluginManager::run(const std::string& name,
                        const PluginDataset& dataset,
                        const std::string& output_dir)
{
    const pham_plugin_v1* descriptor = nullptr;
    bool builtin = false;
    const auto bit = builtins_.find(name);
    if (bit != builtins_.end()) {
        descriptor = bit->second;
        builtin = true;
    } else {
        const auto dit = dynamic_.find(name);
        if (dit != dynamic_.end()) {
            descriptor = dit->second->descriptor;
        }
    }

    if (descriptor == nullptr) {
        // Already loaded under its manifest name and requested again by path:
        // reuse the existing descriptor instead of reloading a second handle.
        std::error_code ec;
        const bool is_file = std::filesystem::is_regular_file(name, ec);
        if (is_file) {
            for (const std::string& loaded_name : dynamic_order_) {
                const auto it = dynamic_.find(loaded_name);
                if (it != dynamic_.end() && it->second->path == name) {
                    descriptor = it->second->descriptor;
                    break;
                }
            }
            if (descriptor == nullptr) {
                descriptor = load_library(name, true);
            }
        }
    }
    if (descriptor == nullptr) {
        // The explicit path may have been loaded under its manifest name; find
        // the newly registered entry by path is unnecessary because run()
        // already has the descriptor pointer from load_library. If we got
        // here the name was not a file and not registered.
        PHAMETRON_THROW(FileNotFound,
                        "plugin '{}' not found (search PHAM_PLUGIN_PATH or "
                        "$PHAMETRON/plugins, or pass a shared-library path)",
                        name);
    }

    DatasetViewStorage storage;
    pham_dataset_v1 view = make_dataset_view(dataset, storage);

    std::vector<const char*> argv_ptrs;
    argv_ptrs.reserve(dataset.args.size());
    for (const std::string& arg : dataset.args) {
        argv_ptrs.push_back(arg.c_str());
    }
    pham_host_v1 host = host_;
    host.struct_size = static_cast<uint32_t>(sizeof(pham_host_v1));
    host.abi_version = PHAM_PLUGIN_ABI_VERSION;
    host.argc = static_cast<int32_t>(argv_ptrs.size());
    host.argv = argv_ptrs.empty() ? nullptr : argv_ptrs.data();
    host.get_parameter = &plugin_parameter_bridge;
    host.parameter_user_data = const_cast<PluginDataset*>(&dataset);
    host.get_pulsar_state = &plugin_pulsar_state_bridge;
    host.pulsar_state_user_data = const_cast<PluginDataset*>(&dataset);
    host.get_derivative = &plugin_derivative_bridge;
    host.derivative_user_data = const_cast<PluginDataset*>(&dataset);
    host.write_tim_with_flag = &plugin_write_tim_bridge;
    host.tim_editor_user_data = const_cast<PluginDataset*>(&dataset);
    RefitBridgeContext refit_context;
    refit_context.dataset = const_cast<PluginDataset*>(&dataset);
    refit_context.storage = &storage;
    refit_context.view = &view;
    host.refit = &plugin_refit_bridge;
    host.refit_user_data = &refit_context;
    host.write_par = &plugin_write_par_bridge;
    host.par_writer_user_data = const_cast<PluginDataset*>(&dataset);
    host.apply_auto_dm = &plugin_auto_dm_bridge;
    host.auto_dm_user_data = const_cast<PluginDataset*>(&dataset);
    host.batch_index = dataset.batch_index;
    host.batch_count = dataset.batch_count;
    host.write_tim_edited = &plugin_write_tim_edited_bridge;
    host.tim_edited_user_data = const_cast<PluginDataset*>(&dataset);
    host.average_data_stride = &plugin_average_data_bridge;
    host.average_data_user_data = const_cast<PluginDataset*>(&dataset);
    host.apply_stridefit = &plugin_stridefit_bridge;
    host.stridefit_user_data = const_cast<PluginDataset*>(&dataset);
    host.apply_dm_stride = &plugin_dm_bridge;
    host.dm_user_data = const_cast<PluginDataset*>(&dataset);
    host.set_parameter_value = &plugin_set_parameter_value_bridge;
    host.parameter_value_user_data = const_cast<PluginDataset*>(&dataset);
    host.set_parameter_fitted = &plugin_set_parameter_fitted_bridge;
    host.parameter_fitted_user_data = const_cast<PluginDataset*>(&dataset);
    host.set_weighted_fit = &plugin_set_weighted_fit_bridge;
    host.weighted_fit_user_data = const_cast<PluginDataset*>(&dataset);
    host.scale_toa_errors = &plugin_scale_toa_errors_bridge;
    host.error_scale_user_data = const_cast<PluginDataset*>(&dataset);
    host.recompute_residuals = &plugin_recompute_residuals_bridge;
    host.recompute_user_data = const_cast<PluginDataset*>(&dataset);
    host.get_source_paths = &plugin_get_source_paths_bridge;
    host.source_paths_user_data = const_cast<PluginDataset*>(&dataset);

    const std::string dir = output_dir.empty() ? std::string(".") : output_dir;
    int status = 0;
    try {
        status = descriptor->run_analysis(&host, &view, dir.c_str());
    } catch (...) {
        PHAMETRON_THROW(InvalidState,
                        "plugin '{}' threw an exception across the C boundary",
                        name);
    }
    if (status != 0) {
        PHAMETRON_THROW(InvalidState, "plugin '{}' failed with status {}", name, status);
    }
    (void)builtin;
}

} // namespace phametron
