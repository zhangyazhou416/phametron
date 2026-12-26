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

#ifdef __cplusplus
}
#endif
