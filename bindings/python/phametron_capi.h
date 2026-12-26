#pragma once

// C ABI for the Python bindings (and any other FFI consumer).
//
// The Python package `phametron` loads this shared library through ctypes,
// keeping the binding independent of the Python C API / ABI and of
// third-party binding generators (the project is offline-first). All
// functions return 0 on success and non-zero on failure, writing a
// human-readable message into `err` when provided.
//
// A session owns one TimingModel + one TimFile + derived residual/design/fit
// state. Functions are not thread-safe for concurrent use of the same
// session; use one session per thread/task.

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct pham_session pham_session;

/// Create/destroy a session.
pham_session* pham_session_new(void);
void pham_session_free(pham_session* session);

/// Library version string (valid for the lifetime of the process).
const char* pham_version(void);

/// Set the PHAMETRON runtime-data environment variable (observatory tables,
/// clock files, ephemeris files). Useful before the first use in Python.
void pham_set_runtime_data(const char* path);

/// Load a .par file, replacing the session's model and clearing TOA/cache/
/// design/fit state.
int pham_session_load_par(pham_session* session,
                          const char* path,
                          char* err,
                          size_t err_len);

/// Load a .tim file (requires load_par first), merging .tim directives,
/// applying par TOFFSET offsets, noise inflation, `-to` flag offsets and
/// FJUMP generation (the CLI pre-processing subset).
int pham_session_load_tim(pham_session* session,
                          const char* path,
                          int32_t jbo,
                          char* err,
                          size_t err_len);

/// Open the solar-system ephemeris from the model's EPHEM (or an explicit
/// override name/path). Required for non-barycentric TOAs; compute_residuals
/// attempts a lazy open and tolerates a missing file for '@'-only data.
int pham_session_open_ephemeris(pham_session* session,
                                const char* override_name,
                                char* err,
                                size_t err_len);

/// Compute residuals for the loaded TOAs (lazy-opens the ephemeris when
/// needed). Clears any stored design matrix / fit solution.
int pham_session_compute_residuals(pham_session* session, char* err, size_t err_len);

/// Results/TOA metadata. Caller allocates arrays of num_toas elements; any
/// output pointer may be NULL to skip it.
uint32_t pham_session_num_toas(const pham_session* session);
const char* pham_session_pulsar_name(const pham_session* session);
const char* pham_session_toa_site(const pham_session* session, uint32_t index);
int pham_session_get_results(pham_session* session,
                             double* sat_mjd,
                             double* bat_mjd,
                             double* residual_seconds,
                             double* error_seconds,
                             double* freq_mhz,
                             int32_t* deleted,
                             char* err,
                             size_t err_len);

/// Parameters.
uint32_t pham_session_num_parameters(const pham_session* session);
const char* pham_session_parameter_name(const pham_session* session, uint32_t index);
int pham_session_get_parameter(const pham_session* session,
                               const char* name,
                               double* value,
                               double* uncertainty,
                               int32_t* fit_flag,
                               int32_t* is_set,
                               int32_t* is_fitted,
                               char* err,
                               size_t err_len);
int pham_session_set_parameter_value(pham_session* session,
                                     const char* name,
                                     double value,
                                     char* err,
                                     size_t err_len);
int pham_session_set_parameter_fit_flag(pham_session* session,
                                        const char* name,
                                        int32_t fit_flag,
                                        char* err,
                                        size_t err_len);
int pham_session_set_weighted_fit(pham_session* session,
                                  int32_t weighted,
                                  char* err,
                                  size_t err_len);
void pham_session_clear_fit_flags(pham_session* session);
int pham_session_set_toa_deleted(pham_session* session,
                                 uint32_t index,
                                 int32_t deleted,
                                 char* err,
                                 size_t err_len);

/// Fit design matrix. build_design computes residuals first when needed.
int pham_session_build_design(pham_session* session, char* err, size_t err_len);
int pham_session_design_shape(const pham_session* session,
                              uint32_t* nrows,
                              uint32_t* data_rows,
                              uint32_t* ncols);
const char* pham_session_design_label(const pham_session* session, uint32_t column);
int32_t pham_session_design_counter(const pham_session* session, uint32_t column);
int pham_session_get_design_column(const pham_session* session,
                                   uint32_t column,
                                   double* values,
                                   uint32_t capacity,
                                   char* err,
                                   size_t err_len);
int pham_session_get_design_residuals(const pham_session* session,
                                      double* values,
                                      uint32_t capacity,
                                      char* err,
                                      size_t err_len);
int pham_session_get_design_errors(const pham_session* session,
                                   double* values,
                                   uint32_t capacity,
                                   char* err,
                                   size_t err_len);

/// Fit: method 0 = QR, 1 = SVD; rescale = reduced-chi2 error rescale;
/// apply = apply parameter updates (and TempoNest postfit projection) and
/// refresh residuals. The design matrix is built first when needed.
int pham_session_fit(pham_session* session,
                     int32_t method,
                     int32_t rescale,
                     int32_t apply,
                     char* err,
                     size_t err_len);
/// Generalised least squares (-dcf/-chol): covariance function file gives
/// C(t_i - t_j), measurement errors on the diagonal, Cholesky whitening + SVD.
/// The design matrix is built first when needed.
int pham_session_fit_gls(pham_session* session,
                         const char* covariance_file,
                         int32_t rescale,
                         int32_t apply,
                         char* err,
                         size_t err_len);
uint32_t pham_session_fit_nparams(const pham_session* session);
double pham_session_fit_chi_squared(const pham_session* session);
double pham_session_fit_update(const pham_session* session, uint32_t index);
double pham_session_fit_uncertainty(const pham_session* session, uint32_t index);
/// Row-major nparams*nparams unscaled covariance when available.
int pham_session_get_covariance(const pham_session* session,
                                double* values,
                                uint32_t capacity,
                                char* err,
                                size_t err_len);

/// Pre-processing (same library functions as the CLI pre-process chain).
/// Invalidates cached residuals/design/fit state.
int pham_session_filter_flags(pham_session* session,
                              const char* const* tokens,
                              uint32_t n_tokens,
                              char* err,
                              size_t err_len);
int pham_session_pass_flags(pham_session* session,
                            const char* const* tokens,
                            uint32_t n_tokens,
                            char* err,
                            size_t err_len);
int pham_session_delete_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len);
int pham_session_modify_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len);
int pham_session_select_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len);
/// -setdm <file> / -trimonly: per-TOA exact `-dm` flags from an MJD/DM table
/// (TOAs outside the table are deleted; trim_only suppresses adding flags).
int pham_session_set_dm_file(pham_session* session,
                             const char* path,
                             int32_t trim_only,
                             char* err,
                             size_t err_len);
/// Add amplitude/86400*sin(0.003*SAT) days to every TOA SAT.
int pham_session_simulate(pham_session* session,
                          double amplitude,
                          char* err,
                          size_t err_len);
/// Set START = last TOA SAT - days (SAT-bound fit flag 1).
int pham_session_set_start_last(pham_session* session,
                                double days,
                                char* err,
                                size_t err_len);
/// Re-reference the model (`centre`, `left`, `right` or an MJD string).
int pham_session_set_epoch(pham_session* session,
                           const char* spec,
                           char* err,
                           size_t err_len);
/// Remove every JUMP (TEMPO2 -nojump). Invalidates cached residuals.
void pham_session_clear_jumps(pham_session* session);

/// Run an analysis plugin (built-in name or shared-library path) against the
/// session's current model/TOAs/residuals. The plugin writes files into
/// `output_dir` (default "."). `args` are the raw plugin argv tokens.
int pham_session_run_plugin(pham_session* session,
                            const char* plugin_name,
                            const char* output_dir,
                            const char* const* args,
                            uint32_t n_args,
                            char* err,
                            size_t err_len);

/// Extended plugin execution: optional extra plugin search directories,
/// optional capture of the plugin's stdout into `stdout_buf` (NUL-terminated,
/// truncated to `stdout_cap`; *stdout_len receives the full byte count).
/// Returns 0 on success.
int pham_session_run_plugin_ex(pham_session* session,
                               const char* plugin_name,
                               const char* output_dir,
                               const char* const* args,
                               uint32_t n_args,
                               const char* const* plugin_dirs,
                               uint32_t n_dirs,
                               int32_t capture_stdout,
                               char* stdout_buf,
                               size_t stdout_cap,
                               size_t* stdout_len,
                               char* err,
                               size_t err_len);

/// Multi-pulsar global fit session (-global semantics). Add one or more
/// pulsars, optionally merge a global par file, compute residuals, fit
/// jointly, then inspect the global solution and per-pulsar results.
typedef struct pham_global_session pham_global_session;
pham_global_session* pham_global_session_new(void);
void pham_global_session_free(pham_global_session* session);
int pham_global_session_add_pulsar(pham_global_session* session,
                                   const char* par_path,
                                   const char* tim_path,
                                   char* err,
                                   size_t err_len);
int pham_global_session_load_global_par(pham_global_session* session,
                                        const char* path,
                                        char* err,
                                        size_t err_len);
int pham_global_session_compute_residuals(pham_global_session* session,
                                          char* err,
                                          size_t err_len);
int pham_global_session_fit(pham_global_session* session,
                            int32_t rescale,
                            char* err,
                            size_t err_len);
uint32_t pham_global_session_num_pulsars(const pham_global_session* session);
const char* pham_global_session_pulsar_name(const pham_global_session* session,
                                            uint32_t index);
uint32_t pham_global_session_fit_nparams(const pham_global_session* session);
const char* pham_global_session_fit_label(const pham_global_session* session,
                                          uint32_t index);
int32_t pham_global_session_fit_is_global(const pham_global_session* session,
                                          uint32_t index);
double pham_global_session_fit_update(const pham_global_session* session, uint32_t index);
double pham_global_session_fit_uncertainty(const pham_global_session* session,
                                           uint32_t index);
double pham_global_session_fit_chi_squared(const pham_global_session* session);
int pham_global_session_get_covariance(const pham_global_session* session,
                                       double* values,
                                       uint32_t capacity,
                                       char* err,
                                       size_t err_len);
uint32_t pham_global_session_num_parameters(const pham_global_session* session,
                                            uint32_t pulsar_index);
const char* pham_global_session_parameter_name(const pham_global_session* session,
                                               uint32_t pulsar_index,
                                               uint32_t parameter_index);
const char* pham_global_session_toa_site(const pham_global_session* session,
                                         uint32_t pulsar_index,
                                         uint32_t toa_index);
int pham_global_session_get_parameter(const pham_global_session* session,
                                      uint32_t pulsar_index,
                                      const char* name,
                                      double* value,
                                      double* uncertainty,
                                      int32_t* fit_flag,
                                      int32_t* is_set,
                                      int32_t* is_fitted,
                                      char* err,
                                      size_t err_len);
int pham_global_session_write_par(const pham_global_session* session,
                                  uint32_t pulsar_index,
                                  const char* path,
                                  char* err,
                                  size_t err_len);
uint32_t pham_global_session_num_toas(const pham_global_session* session,
                                      uint32_t pulsar_index);
int pham_global_session_get_results(pham_global_session* session,
                                    uint32_t pulsar_index,
                                    double* sat_mjd,
                                    double* bat_mjd,
                                    double* residual_seconds,
                                    double* error_seconds,
                                    double* freq_mhz,
                                    int32_t* deleted,
                                    char* err,
                                    size_t err_len);

/// JSON array describing built-in and discoverable plugins (valid until the
/// next call on the same thread; returns nullptr on error with `err` set).
const char* pham_list_plugins_json(const char* const* plugin_dirs,
                                   uint32_t n_dirs,
                                   char* err,
                                   size_t err_len);

/// Outputs. write_side_outputs writes ifunc.dat / clockOffset.dat /
/// telescopeXYZ.dat / <PSR>.dm/.cm into the current working directory.
int pham_session_write_par(const pham_session* session,
                           const char* path,
                           char* err,
                           size_t err_len);
int pham_session_write_residuals(const pham_session* session,
                                 const char* path,
                                 int32_t classic_residuals_dat,
                                 char* err,
                                 size_t err_len);
int pham_session_write_tim(const pham_session* session,
                           const char* path,
                           char* err,
                           size_t err_len);
int pham_session_write_side_outputs(const pham_session* session,
                                    char* err,
                                    size_t err_len);
/// Generate polycos (-polyco syntax: "MJD1 MJD2 NSPAN NCOEFF MAXHA SITE
/// FREQ"); files are written into the current working directory using
/// `file_prefix` (polyco_new.dat / newpolyco.dat).
int pham_session_write_polyco(pham_session* session,
                              const char* spec,
                              const char* file_prefix,
                              char* err,
                              size_t err_len);
/// Build the 2D Chebyshev predictor (-pred syntax: "site mjd1 mjd2 freq1
/// freq2 ntimecoeff nfreqcoeff seg_length_s"), writing t2pred.dat in the
/// current working directory.
int pham_session_write_predictor(pham_session* session,
                                 const char* spec,
                                 char* err,
                                 size_t err_len);

#ifdef __cplusplus
}
#endif
