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

/// Host-side services available to a plugin. Opaque beyond the fields listed
/// here; plugins must check `struct_size` before reading optional newer fields.
typedef struct pham_host_v1 {
    uint32_t struct_size;
    uint32_t abi_version;
    void (*log)(void* user_data, int level, const char* message);
    void* log_user_data;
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
