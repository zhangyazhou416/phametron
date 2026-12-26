#pragma once

// Runtime analysis-plugin C ABI (v1).
//
// This is Phametron's *own* stable plugin boundary — deliberately NOT the
// TEMPO2 `pulsar` struct ABI. A plugin is a shared library exporting
// `pham_plugin_entry_v1`; the host passes only plain C structs, opaque host
// handles and pointers to value snapshots, so plugins stay independent of
// Phametron's C++ classes, STL layout and compiler version.
//
// Rules for plugin authors:
//   - compile with a C or C++ compiler matching the platform's C ABI;
//   - fill `struct_size` on the descriptor and on any host-provided structs;
//   - return 0 on success, non-zero on failure;
//   - never let exceptions cross the C boundary;
//   - write analysis outputs under `output_dir` (or use host->log for
//     diagnostics).
//
// ABI versioning: PHAM_PLUGIN_ABI_VERSION is bumped on any incompatible change.
// The host passes its supported version to the entry point; a plugin returns
// nullptr when it cannot serve that version.

#include <stdint.h>

#if defined(_WIN32)
#define PHAM_PLUGIN_EXPORT __declspec(dllexport)
#elif defined(__GNUC__) || defined(__clang__)
#define PHAM_PLUGIN_EXPORT __attribute__((visibility("default")))
#else
#define PHAM_PLUGIN_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

#define PHAM_PLUGIN_ABI_VERSION 1u
#define PHAM_PLUGIN_ENTRY_SYMBOL "pham_plugin_entry_v1"

/// Log levels passed to pham_host_v1.log.
enum pham_plugin_log_level_v1 {
    PHAM_PLUGIN_LOG_DEBUG = 0,
    PHAM_PLUGIN_LOG_INFO = 1,
    PHAM_PLUGIN_LOG_WARN = 2,
    PHAM_PLUGIN_LOG_ERROR = 3
};

/// One numeric model parameter queried through host->get_parameter.
typedef struct pham_parameter_v1 {
    long double value;
    double uncertainty;
    int32_t is_set;   ///< non-zero when the parameter appears in the model
    int32_t fit_flag; ///< raw .par fit flag (START/FINISH: 1 = SAT, 2 = BAT)
} pham_parameter_v1;

/// Optional extended per-TOA snapshot (ABI v1 tail extension). The host
/// allocates this next to pham_dataset_v1 and points dataset->extras at it;
/// plugins must check `struct_size` before reading fields and must tolerate
/// any pointer being nullptr (the corresponding data is unavailable).
///
/// Conventions:
///   - `flag_names`/`flag_values` form a flattened list; `flag_offsets` has
///     n_toas + 1 entries indexing into them. Names are TEMPO2-style flag
///     IDs including the leading '-' (e.g. "-f").
///   - 3-vector arrays (`earth_ssb`, `zenith`, ...) hold n_toas * 3 doubles,
///     component-major within each TOA: [i*3 + 0..2].
///   - `shapiro_planet_seconds` holds n_toas * 5 doubles in the order Venus,
///     Jupiter, Saturn, Uranus, Neptune.
///   - The `*_seconds` arrays are seconds unless named `*_mjd` (days).
typedef struct pham_toa_extras_v1 {
    uint32_t struct_size;
    uint32_t n_toas;

    /// Per-TOA strings and flags.
    const char* const* archive; ///< .tim archive/profile name
    const uint32_t* flag_offsets;
    const char* const* flag_names;
    const char* const* flag_values;

    /// High-precision time, phase and residual fields.
    const long double* sat_mjd;
    const long double* bat_mjd;  ///< TEMPO2 obsn.bat (pre-Shklovskii)
    const long double* bbat_mjd; ///< TEMPO2 obsn.bbat
    const long double* pet_mjd;
    const long double* torb_seconds;
    const long double* residual_seconds;
    const long double* prefit_residual_seconds;
    const long double* residualtn_seconds;
    const long double* phase_cycles;
    const long double* tt_tb_correction_seconds;
    const long double* ut1_correction_seconds;
    const long double* roemer_seconds;
    const int64_t* pulse_number;

    /// Clock correction chain (TEMPO2 obsn.correctionsTT).
    const uint32_t* clock_step_offsets; ///< n_toas + 1
    const double* clock_step_corrections;
    const char* const* clock_step_corrects_to;
    const double* clock_correction_seconds;

    /// Per-TOA delay and diagnostic fields.
    const double* error_seconds;
    const double* error_us; ///< TOA error in microseconds (obsn.toaErr)
    const double* freq_ssb_hz;
    const double* einstein_rate;
    const double* shapiro_sun_seconds;
    const double* shapiro_planet_seconds;
    const double* troposphere_seconds;
    const double* tdis1_seconds;
    const double* tdis2_seconds;
    const double* spherical_solar_wind;
    const double* average_residual_seconds;
    const double* average_error_seconds;

    /// Geometry / ephemeris state (3-vectors, n_toas * 3).
    const double* earth_ssb;
    const double* earth_ssb_velocity;
    const double* sun_ssb;
    const double* sun_earth;
    const double* observatory_earth;
    const double* site_velocity;
    const double* zenith;
    const double* psr_position; ///< PM-propagated unit vector (obsn.psrPos)

    /// TempoNest fitted noise realisations and their 1-sigma errors.
    const double* tn_red_signal;
    const double* tn_dm_signal;
    const double* tn_chrom_signal;
    const double* swgp_signal;
    const double* tn_white_signal;
    const double* tn_red_err;
    const double* tn_dm_err;
    const double* tn_chrom_err;
    const double* swgp_err;
    const double* tn_white_err;
} pham_toa_extras_v1;

/// Optional fit-result snapshot for covariance/diagnostic plugins (matrix).
/// `covariance` is row-major n_params x n_params; `labels` are the display
/// labels in TEMPO2 matrix order (YOFF, F0, JUMP_1, ...).
typedef struct pham_fit_info_v1 {
    uint32_t struct_size;
    uint32_t n_params;
    uint32_t n_fit;
    uint32_t n_free;
    uint32_t n_global;
    double chisq;
    const double* covariance;
    const char* const* labels;
} pham_fit_info_v1;

/// One flag edit applied by write_tim_edited. `values` has n_toas entries:
/// nullptr leaves that TOA unchanged, an empty string removes the flag from
/// that TOA, and any other string replaces the first occurrence or appends it.
/// When `remove_existing` is non-zero every occurrence of `flag_name` is
/// removed from every TOA before the per-TOA values are applied.
typedef struct pham_tim_flag_edit_v1 {
    uint32_t struct_size;
    uint32_t remove_existing;
    const char* flag_name;
    const char* const* values;
} pham_tim_flag_edit_v1;

/// AverageData per-stride host-service request/result (see averageData plugin).
/// `par_path`/`tim_path` empty use the host's current source files; `output_dir`
/// receives short.tim / strideN.res / strideN diagnostics.
typedef struct pham_average_data_request_v1 {
    uint32_t struct_size;
    uint32_t stride_index;
    uint32_t n_add_flags;
    int32_t fit_f0;
    double mjd1;
    double mjd2;
    const char* par_path;
    const char* tim_path;
    const char* output_dir;
    const char* const* add_flags;
    char* flag_values; ///< output buffer: n_add_flags * flag_value_stride bytes
    uint32_t flag_value_stride;
} pham_average_data_request_v1;

typedef struct pham_average_data_result_v1 {
    uint32_t struct_size;
    uint32_t nfit;
    long double sat_mjd;
    double freq_mhz;
    double error_us;
    char site[64];
} pham_average_data_result_v1;

/// TEMPO2 stridefit2 sliding-window fit request (ABI v1 tail extension).
typedef struct pham_stridefit_request_v1 {
    uint32_t struct_size;
    uint32_t n_params;
    int32_t delta;
    int32_t delta_correct_epoch;
    int32_t write_pars;
    double start;
    double end;
    double dt;
    double width;
    const char* par_path;
    const char* tim_path;
    const char* output_dir;
    const char* const* params;
} pham_stridefit_request_v1;

/// TEMPO2 dm plugin per-stride request/result (ABI v1 tail extension).
typedef struct pham_dm_request_v1 {
    uint32_t struct_size;
    uint32_t stride_index;
    int32_t fit_f0;
    double mjd1;
    double mjd2;
    const char* par_path;
    const char* tim_path;
} pham_dm_request_v1;

typedef struct pham_dm_result_v1 {
    uint32_t struct_size;
    uint32_t nfit;
    double epoch_mjd;
    double dm;
    double dm_error;
} pham_dm_result_v1;

/// Host-side services available to a plugin. Opaque beyond the fields listed
/// here; plugins must check `struct_size` before reading optional newer fields.
/// Fields after `log_user_data` are ABI v1 tail extensions (same ABI version;
/// older plugins simply ignore them because their struct_size is smaller).
typedef struct pham_host_v1 {
    uint32_t struct_size;
    uint32_t abi_version;
    void (*log)(void* user_data, int level, const char* message);
    void* log_user_data;

    /// Plugin arguments (the host command line's plugin arguments, in order;
    /// argv[0] is the first argument, not a program name). May be empty.
    int32_t argc;
    const char* const* argv;

    /// Query a numeric model parameter by canonical name (e.g. "F0",
    /// "PEPOCH", "START"). Returns 1 when found, 0 otherwise.
    int (*get_parameter)(void* user_data, const char* name, pham_parameter_v1* out);
    void* parameter_user_data;

    /// Model-level pulsar sky state (TEMPO2 posPulsar / velPulsar):
    /// position[3] is the unit pointing vector and velocity[3] the proper
    /// motion in radians per century.
    void (*get_pulsar_state)(void* user_data, double position[3], double velocity[3]);
    void* pulsar_state_user_data;

    /// Residual derivative w.r.t. one fit parameter at a TOA (the same
    /// scaled column value used by the design matrix). Returns 1 when the
    /// parameter has derivative support, 0 otherwise.
    int (*get_derivative)(void* user_data,
                          uint32_t toa_index,
                          const char* name,
                          double* value);
    void* derivative_user_data;

    /// Write the host's current .tim file to `path` after editing one flag:
    /// remove every `remove_flag` (nullable, e.g. "-pnadd"), then either
    /// replace the first existing `flag_name` or append it at the end.
    /// `flag_values` has n_toas entries; nullptr entries leave that TOA's
    /// flag unchanged. Returns 1 on success, 0 on failure.
    int (*write_tim_with_flag)(void* user_data,
                               const char* path,
                               const char* flag_name,
                               const char* const* flag_values,
                               const char* remove_flag);
    void* tim_editor_user_data;

    /// Refit the host model after optionally overriding the deleted state of
    /// every TOA (`deleted_override` has n_toas entries, or nullptr to keep
    /// the current states). The host saves/restores the original deleted
    /// states, refits one iteration, recomputes residuals and refreshes the
    /// snapshot arrays in place. Returns 1 on success, 0 on failure.
    int (*refit)(void* user_data, const int32_t* deleted_override, uint32_t n_toas);
    void* refit_user_data;

    /// Write the host's current model to a .par file at `path`. Returns 1 on
    /// success, 0 on failure.
    int (*write_par)(void* user_data, const char* path);
    void* par_writer_user_data;

    /// Configure a DMMODEL grid on the host model and write the resulting
    /// parameter file (the autoDM host service). Returns 1 on success.
    int (*apply_auto_dm)(void* user_data,
                         double dm_dt,
                         double cm_dt,
                         int32_t mode,
                         const char* output_par_path);
    void* auto_dm_user_data;

    /// Position of the current pulsar in a multi-model run (0-based) and the
    /// total number of models in the run. Single-model runs have (0, 1).
    int32_t batch_index;
    int32_t batch_count;

    /// Write an edited copy of the host .tim file to `path` (ABI v1 tail
    /// extension). Supports multiple flag edits, deleting flags, editing
    /// several flags/TOAs at once and temporarily overriding TOA deleted
    /// states without mutating the host's in-memory TOA sequence.
    /// `deleted_override` is nullptr or has n_toas entries.
    /// `edits` has n_edits entries; `remove_flags` (optional) has
    /// n_remove_flags flag names removed from every TOA before edits.
    /// Returns 1 on success, 0 on failure.
    int (*write_tim_edited)(void* user_data,
                            const char* path,
                            const int32_t* deleted_override,
                            uint32_t n_toas,
                            const pham_tim_flag_edit_v1* edits,
                            uint32_t n_edits,
                            const char* const* remove_flags,
                            uint32_t n_remove_flags);
    void* tim_edited_user_data;

    /// Host service implementing one averageData stride (fresh par/tim read,
    /// short.tim, re-epoch, offset/F0 fit, pseudo TOA iteration and stride
    /// diagnostics). Returns 1 on success, 0 on failure (ABI v1 tail).
    int (*average_data_stride)(void* user_data,
                               const pham_average_data_request_v1* request,
                               pham_average_data_result_v1* result);
    void* average_data_user_data;

    /// Host service implementing TEMPO2 stridefit2 (sliding-window fits over
    /// fresh par/tim, writing stridefit.out). Returns 1 on success.
    int (*apply_stridefit)(void* user_data, const pham_stridefit_request_v1* request);
    void* stridefit_user_data;

    /// Host service implementing one TEMPO2 dm-plugin stride (fresh par/tim,
    /// re-epoch, DM(+F0) fit). Returns 1 on success.
    int (*apply_dm_stride)(void* user_data,
                           const pham_dm_request_v1* request,
                           pham_dm_result_v1* result);
    void* dm_user_data;

    /// Interactive-plot host services (ABI v1 tail extension):
    /// set a parameter value, toggle its fit flag, toggle weighted fitting,
    /// multiply all TOA errors, recompute residuals with an optional deleted
    /// mask, and query the source par/tim paths. All return 1 on success
    /// (get_source_paths returns void and may provide null pointers).
    int (*set_parameter_value)(void* user_data, const char* name, double value);
    void* parameter_value_user_data;
    int (*set_parameter_fitted)(void* user_data, const char* name, int32_t fitted);
    void* parameter_fitted_user_data;
    int (*set_weighted_fit)(void* user_data, int32_t weighted);
    void* weighted_fit_user_data;
    int (*scale_toa_errors)(void* user_data, double factor);
    void* error_scale_user_data;
    int (*recompute_residuals)(void* user_data,
                               const int32_t* deleted_override,
                               uint32_t n_toas);
    void* recompute_user_data;
    void (*get_source_paths)(void* user_data,
                             const char** par_path,
                             const char** tim_path);
    void* source_paths_user_data;
} pham_host_v1;

/// Read-only snapshot of one pulsar's residuals, built by the host. All arrays
/// have `n_toas` entries. `deleted[i]` is non-zero for deleted TOAs.
typedef struct pham_dataset_v1 {
    uint32_t struct_size;
    uint32_t n_toas;
    const char* pulsar_name;
    const double* sat_mjd;
    const double* bat_mjd;
    const double* residual_seconds;
    const double* error_seconds;
    const double* freq_mhz;
    const int32_t* deleted;
    const char* const* sites; ///< observatory codes (may be nullptr)
    /// ABI v1 tail extension: optional extended per-TOA snapshot. Nullptr
    /// when unavailable; check `struct_size` before reading this field.
    const pham_toa_extras_v1* extras;
    /// ABI v1 tail extension: optional fit-result snapshot (covariance and
    /// display labels). Nullptr when no fit snapshot is available.
    const pham_fit_info_v1* fit;
} pham_dataset_v1;

/// Plugin descriptor returned by pham_plugin_entry_v1.
typedef struct pham_plugin_v1 {
    uint32_t struct_size;
    uint32_t abi_version;
    const char* name;
    const char* version;
    const char* description;
    /// Run the analysis; write files into `output_dir`; return 0 on success.
    int (*run_analysis)(const pham_host_v1* host,
                        const pham_dataset_v1* dataset,
                        const char* output_dir);
    /// Optional cleanup called once before the host unloads the library.
    void (*shutdown)(void);
} pham_plugin_v1;

typedef const pham_plugin_v1* (*pham_plugin_entry_v1_fn)(uint32_t host_abi_version);

#ifdef __cplusplus
}
#endif
