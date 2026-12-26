// Runtime analysis-plugin manager — see plugin_manager.hpp and
// plugin/plugin_api.h.

#include "phametron/plugin/plugin_manager.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/core/runtime_data.hpp"

#include <algorithm>
#include <cmath>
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

pham_dataset_v1 make_dataset_view(const PluginDataset& dataset,
                                  std::vector<const char*>& site_ptrs)
{
    const std::size_t n = dataset.sat_mjd.size();
    site_ptrs.clear();
    if (dataset.sites.size() == n) {
        site_ptrs.reserve(n);
        for (const std::string& site : dataset.sites) {
            site_ptrs.push_back(site.c_str());
        }
    }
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
    view.sites = site_ptrs.size() == n && n > 0 ? site_ptrs.data() : nullptr;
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

    std::vector<const char*> site_ptrs;
    const pham_dataset_v1 view = make_dataset_view(dataset, site_ptrs);
    const std::string dir = output_dir.empty() ? std::string(".") : output_dir;
    int status = 0;
    try {
        status = descriptor->run_analysis(&host_, &view, dir.c_str());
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
