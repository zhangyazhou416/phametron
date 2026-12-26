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
#include <functional>
#include <map>
#include <memory>
#include <optional>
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

/// One numeric model parameter returned by the host parameter callback.
struct PluginParameter {
    long double value = 0;
    double uncertainty = 0;
    bool is_set = false;
    int fit_flag = 0;
};

/// Fit-result snapshot handed to plugins as pham_fit_info_v1.
struct PluginFitInfo {
    uint32_t n_params = 0;
    uint32_t n_fit = 0;
    uint32_t n_free = 0;
    uint32_t n_global = 0;
    double chisq = 0.0;
    std::vector<double> covariance;  ///< row-major n_params x n_params
    std::vector<std::string> labels; ///< TEMPO2 matrix display labels
};

/// One multi-flag edit passed through PluginDataset::write_tim_edited.
struct PluginTimFlagEdit {
    std::string flag_name;
    std::vector<std::optional<std::string>> values; // empty optional = unchanged
    bool remove_existing = false;
};

/// Per-stride averageData request/result (see pham_average_data_* structs).
struct PluginAverageDataRequest {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
    bool fit_f0 = false;
    int stride_index = 0;
    std::string par_path;
    std::string tim_path;
    std::string output_dir;
    std::vector<std::string> add_flags;
};

struct PluginAverageDataResult {
    long double sat_mjd = 0.0L;
    double freq_mhz = 0.0;
    double error_us = 0.0;
    uint32_t nfit = 0;
    std::string site;
    std::vector<std::string> flag_values;
};

/// TEMPO2 stridefit2 request (see pham_stridefit_request_v1).
struct PluginStrideFitRequest {
    double start = 0.0;
    double end = 999999.0;
    double dt = 100.0;
    double width = 100.0;
    bool delta = false;
    bool delta_correct_epoch = false;
    bool write_pars = false;
    std::string par_path;
    std::string tim_path;
    std::string output_dir;
    std::vector<std::string> params;
};

/// TEMPO2 dm plugin stride request/result (see pham_dm_* structs).
struct PluginDmRequest {
    double mjd1 = 0.0;
    double mjd2 = 0.0;
    bool fit_f0 = false;
    int stride_index = 0;
    std::string par_path;
    std::string tim_path;
};

struct PluginDmResult {
    uint32_t nfit = 0;
    double epoch_mjd = 0.0;
    double dm = 0.0;
    double dm_error = 0.0;
};

/// Owned value snapshot handed to plugins as pham_dataset_v1 / extras. Keep
/// vectors alive for the duration of PluginManager::run (the manager builds
/// the C views internally and owns temporary string pointer arrays).
/// Extended fields are optional; leave them empty (or give them n_toas
/// entries) when constructing a dataset by hand.
struct PluginDataset {
    std::string pulsar_name;
    std::vector<double> sat_mjd;
    std::vector<double> bat_mjd;
    std::vector<double> residual_seconds;
    std::vector<double> error_seconds;
    std::vector<double> freq_mhz;
    std::vector<int32_t> deleted;
    std::vector<std::string> sites;

    /// Raw plugin arguments (host->argc / host->argv).
    std::vector<std::string> args;

    // --- extended per-TOA snapshot (see pham_toa_extras_v1) ---------------
    std::vector<long double> sat_mjd_ld;
    std::vector<long double> bat_mjd_ld;  // TEMPO2 obsn.bat
    std::vector<long double> bbat_mjd_ld; // TEMPO2 obsn.bbat
    std::vector<long double> pet_mjd_ld;
    std::vector<long double> torb_seconds_ld;
    std::vector<long double> residual_seconds_ld;
    std::vector<long double> prefit_residual_seconds_ld;
    std::vector<long double> residualtn_seconds_ld;
    std::vector<long double> phase_cycles;
    std::vector<long double> tt_tb_correction_seconds_ld;
    std::vector<long double> ut1_correction_seconds_ld;
    std::vector<long double> roemer_seconds_ld;
    std::vector<int64_t> pulse_number;

    std::vector<std::string> archive;
    std::vector<uint32_t> flag_offsets; // n_toas + 1
    std::vector<std::string> flag_names;
    std::vector<std::string> flag_values;

    std::vector<uint32_t> clock_step_offsets; // n_toas + 1
    std::vector<double> clock_step_corrections;
    std::vector<std::string> clock_step_corrects_to;
    std::vector<double> clock_correction_seconds;

    std::vector<double> error_us;
    std::vector<double> freq_ssb_hz;
    std::vector<double> einstein_rate;
    std::vector<double> shapiro_sun_seconds;
    std::vector<double> shapiro_planet_seconds; // n_toas * 5
    std::vector<double> troposphere_seconds;
    std::vector<double> tdis1_seconds;
    std::vector<double> tdis2_seconds;
    std::vector<double> spherical_solar_wind;
    std::vector<double> average_residual_seconds;
    std::vector<double> average_error_seconds;

    std::vector<double> earth_ssb;          // n_toas * 3
    std::vector<double> earth_ssb_velocity; // n_toas * 3
    std::vector<double> sun_ssb;            // n_toas * 3
    std::vector<double> sun_earth;          // n_toas * 3
    std::vector<double> observatory_earth;  // n_toas * 3
    std::vector<double> site_velocity;      // n_toas * 3
    std::vector<double> zenith;             // n_toas * 3
    std::vector<double> psr_position;       // n_toas * 3

    std::vector<double> tn_red_signal;
    std::vector<double> tn_dm_signal;
    std::vector<double> tn_chrom_signal;
    std::vector<double> swgp_signal;
    std::vector<double> tn_white_signal;
    std::vector<double> tn_red_err;
    std::vector<double> tn_dm_err;
    std::vector<double> tn_chrom_err;
    std::vector<double> swgp_err;
    std::vector<double> tn_white_err;

    /// Optional fit-result snapshot (matrix plugin).
    std::optional<PluginFitInfo> fit;

    // --- host callbacks -----------------------------------------------------
    /// Query a model parameter by name (canonical or case-insensitive).
    std::function<bool(const std::string&, PluginParameter&)> get_parameter;
    /// Model-level pulsar position/velocity (TEMPO2 posPulsar/velPulsar).
    std::function<void(double position[3], double velocity[3])> get_pulsar_state;
    /// Design-matrix derivative for one TOA and parameter name.
    std::function<bool(uint32_t toa_index, const std::string&, double&)> get_derivative;
    /// Rewrite the host TOA sequence to `path` with one flag edited per TOA.
    /// `values[i]` empty means leave TOA i unchanged; `remove_flag` empty
    /// means remove nothing.
    std::function<bool(const std::string& path,
                       const std::string& flag_name,
                       const std::vector<std::optional<std::string>>& values,
                       const std::string& remove_flag)>
        write_tim_with_flag;
    /// Rewrite the host TOA sequence with multiple flag edits, optional
    /// globally removed flags and optional temporary deleted states.
    std::function<bool(const std::string& path,
                       const std::vector<int32_t>& deleted_override,
                       const std::vector<PluginTimFlagEdit>& edits,
                       const std::vector<std::string>& remove_flags)>
        write_tim_edited;
    /// Refit with optional temporary deleted mask; updates the snapshot.
    std::function<bool(const int32_t* deleted_override, uint32_t n_toas)> refit;
    /// Write the host model to a .par file.
    std::function<bool(const std::string& path)> write_par;
    /// Host service for autoDM (configure DMMODEL grid + write par).
    std::function<bool(double dm_dt,
                       double cm_dt,
                       int32_t mode,
                       const std::string& output_par_path)>
        apply_auto_dm;
    /// Host service for averageData stride processing.
    std::function<bool(const PluginAverageDataRequest&, PluginAverageDataResult&)>
        average_data_stride;
    /// Host service for stridefit2.
    std::function<bool(const PluginStrideFitRequest&)> apply_stridefit;
    /// Host service for dm-plugin per-stride fits.
    std::function<bool(const PluginDmRequest&, PluginDmResult&)> apply_dm_stride;
    /// Interactive plot host services.
    std::function<bool(const std::string& name, double value)> set_parameter_value;
    std::function<bool(const std::string& name, bool fitted)> set_parameter_fitted;
    std::function<bool(bool weighted)> set_weighted_fit;
    std::function<bool(double factor)> scale_toa_errors;
    std::function<bool(const int32_t* deleted_override, uint32_t n_toas)>
        recompute_residuals;
    std::function<void(const char** par_path, const char** tim_path)> get_source_paths;
    /// Multi-model batch position/count exposed through host->batch_index/count.
    int32_t batch_index = 0;
    int32_t batch_count = 1;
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
