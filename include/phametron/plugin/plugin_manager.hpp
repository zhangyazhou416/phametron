#pragma once

// Runtime plugin manager — see plugin/plugin_api.h for the C ABI.
//
// Built-in analysis plugins are registered directly in C++ (same descriptor
// shape, no dlopen). External plugins are shared libraries discovered in
// PHAM_PLUGIN_PATH (colon/semicolon separated), $PHAMETRON/plugins and any
// caller-supplied directories. Loading uses dlopen/LoadLibrary with a strict
// ABI + struct-size check; failures in discovery are logged and skipped,
// while explicitly requested plugins fail loudly.

#include "phametron/plugin/plugin_api.h"

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace phametron {

/// Metadata shown by --list-plugins.
struct PluginInfo {
    std::string name;
    std::string version;
    std::string description;
    std::string path; ///< empty for built-in plugins
    bool builtin = false;
};

/// Owned value snapshot handed to plugins as pham_dataset_v1. Keep vectors
/// alive for the duration of PluginManager::run (the manager builds the C
/// view internally and owns temporary string pointer arrays).
struct PluginDataset {
    std::string pulsar_name;
    std::vector<double> sat_mjd;
    std::vector<double> bat_mjd;
    std::vector<double> residual_seconds;
    std::vector<double> error_seconds;
    std::vector<double> freq_mhz;
    std::vector<int32_t> deleted;
    std::vector<std::string> sites;
};

/// Loads and runs built-in + runtime analysis plugins.
class PluginManager
{
public:
    PluginManager();
    ~PluginManager();

    PluginManager(const PluginManager&) = delete;
    PluginManager& operator=(const PluginManager&) = delete;

    /// Append a plugin search directory (missing directories are ignored at
    /// discovery time, matching optional plugin trees).
    void add_search_path(const std::string& directory);

    /// Default search paths in priority order:
    ///   1. PHAM_PLUGIN_PATH entries (os path-list separator)
    ///   2. $PHAMETRON/plugins when PHAMETRON is set
    static std::vector<std::string> default_search_paths();

    /// Scan every registered search path for shared libraries exporting
    /// pham_plugin_entry_v1. Invalid files are skipped with a warning; legacy
    /// TEMPO2 `.t2` plugins are reported as unsupported and skipped.
    void discover();

    /// Built-ins followed by discovered runtime plugins (deterministic order).
    std::vector<PluginInfo> list() const;

    bool has(const std::string& name) const;

    /// Run a plugin by registered name, or by explicit path to a shared
    /// library. Throws Error(FileNotFound) when not found and
    /// Error(InvalidState) when loading/ABI/callback fails.
    /// `output_dir` is passed to the plugin; empty means ".".
    void run(const std::string& name,
             const PluginDataset& dataset,
             const std::string& output_dir = ".");

private:
    struct LoadedPlugin {
        void* handle = nullptr;
        const pham_plugin_v1* descriptor = nullptr;
        std::string path;
    };

    const pham_plugin_v1* load_library(const std::string& path, bool explicit_request);
    void load_and_register(const std::string& path, bool explicit_request);

    std::vector<std::string> search_paths_;
    std::vector<std::string> scanned_paths_;
    std::map<std::string, const pham_plugin_v1*> builtins_;
    std::vector<std::string> builtin_order_;
    std::map<std::string, std::shared_ptr<LoadedPlugin>> dynamic_;
    std::vector<std::string> dynamic_order_;
    pham_host_v1 host_{};
};

} // namespace phametron
