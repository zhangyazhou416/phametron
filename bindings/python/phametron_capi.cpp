// C ABI for the Python bindings — see phametron_capi.h.

#include "phametron_capi.h"

#include "internal/log_macros.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/output_files.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/residual_file.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#ifndef PHAMETRON_VERSION_STR
#define PHAMETRON_VERSION_STR "0.1.0"
#endif

struct pham_session {
    phametron::TimingModel model;
    phametron::TimFile tim;
    std::vector<phametron::ToaCache> caches;
    std::unique_ptr<phametron::Ephemeris> ephemeris;
    std::string ephemeris_override;
    bool par_loaded = false;
    bool tim_loaded = false;
    bool residuals_ready = false;
    std::optional<phametron::DesignMatrix> design;
    std::optional<phametron::FitSolution> solution;
    std::vector<phametron::FitColumnLabel> labels;
    std::vector<std::string> label_strings;
};

namespace {

void write_error(char* err, size_t err_len, const std::string& message)
{
    if (err == nullptr || err_len == 0) {
        return;
    }
    const size_t n = std::min(message.size(), err_len - 1);
    std::memcpy(err, message.data(), n);
    err[n] = '\0';
}

template <typename Fn>
int guarded(char* err, size_t err_len, Fn&& fn) noexcept
{
    try {
        fn();
        return 0;
    } catch (const phametron::Error& error) {
        write_error(err, err_len, error.what());
        return 1;
    } catch (const std::exception& error) {
        write_error(err, err_len, error.what());
        return 1;
    } catch (...) {
        write_error(err, err_len, "unknown error in phametron session");
        return 1;
    }
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris_impl(pham_session& session,
                                                          const char* override_name)
{
    std::string ephem_name = session.model.config().ephem.empty()
                                 ? std::string("DE405")
                                 : session.model.config().ephem;
    if (override_name != nullptr && override_name[0] != '\0') {
        ephem_name = override_name;
        session.model.config().ephem = ephem_name;
    }
    const std::string path =
        (session.model.config().ephem_direct || ephem_name.find('/') != std::string::npos)
            ? ephem_name
            : phametron::resolve_ephemeris_path(ephem_name);
    return phametron::Ephemeris::open(path, session.model.config().units != "TDB");
}

void ensure_ephemeris(pham_session& session)
{
    if (session.ephemeris != nullptr) {
        return;
    }
    try {
        session.ephemeris = open_ephemeris_impl(session, nullptr);
    } catch (const phametron::Error&) {
        // '@'-only datasets work without an ephemeris; non-barycentric TOAs
        // will surface the EphemerisError from compute_residuals.
        session.ephemeris.reset();
    }
}

void run_residuals(pham_session& session)
{
    if (!session.par_loaded) {
        PHAMETRON_THROW(InvalidState, "no parameter file loaded (call load_par first)");
    }
    if (!session.tim_loaded) {
        PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
    }
    ensure_ephemeris(session);
    session.caches = phametron::compute_residuals(session.model,
                                                  session.tim.toas,
                                                  session.ephemeris.get());
    session.residuals_ready = true;
}

void clear_fit_cache(pham_session& session)
{
    session.design.reset();
    session.solution.reset();
    session.labels.clear();
    session.label_strings.clear();
}

void build_design_impl(pham_session& session)
{
    if (!session.residuals_ready) {
        run_residuals(session);
    }
    session.design =
        phametron::build_design_matrix(session.model, session.tim.toas, session.caches);
    session.solution.reset();
    session.labels.clear();
    session.label_strings.clear();
    for (std::size_t j = 0; j < session.design->columns.size(); ++j) {
        session.labels.push_back(phametron::fit_column_label(*session.design, j));
        session.label_strings.push_back(session.labels.back().label);
    }
}

} // namespace

extern "C" {

pham_session* pham_session_new(void) { return new (std::nothrow) pham_session(); }

void pham_session_free(pham_session* session) { delete session; }

const char* pham_version(void) { return PHAMETRON_VERSION_STR; }

void pham_set_runtime_data(const char* path)
{
    if (path == nullptr) {
        return;
    }
#if defined(_WIN32)
    _putenv_s("PHAMETRON", path);
#else
    setenv("PHAMETRON", path, 1);
#endif
}

int pham_session_load_par(pham_session* session,
                          const char* path,
                          char* err,
                          size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        phametron::TimingModel parsed = phametron::read_par_file(path);
        session->model = std::move(parsed);
        session->tim = phametron::TimFile{};
        session->caches.clear();
        session->ephemeris.reset();
        session->ephemeris_override.clear();
        session->par_loaded = true;
        session->tim_loaded = false;
        session->residuals_ready = false;
        clear_fit_cache(*session);
    });
}

int pham_session_load_tim(pham_session* session,
                          const char* path,
                          int32_t jbo,
                          char* err,
                          size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->par_loaded) {
            PHAMETRON_THROW(InvalidState, "load_par must be called before load_tim");
        }
        phametron::TimFile parsed = jbo != 0 ? phametron::read_jbo_tim_file(path)
                                             : phametron::read_tim_file(path);
        phametron::merge_tim_phase_jumps(session->model, parsed.header);
        phametron::merge_tim_noise(session->model, parsed.header.noise);
        if (parsed.header.mode_set) {
            session->model.config().weighted_fit = parsed.header.mode != 0;
        }
        phametron::apply_par_toa_offsets(session->model, parsed.toas);
        phametron::apply_noise_inflation(session->model, parsed.toas);
        phametron::apply_toa_flag_time_offsets(parsed.toas);
        phametron::generate_fjump(session->model, parsed.toas);
        session->tim = std::move(parsed);
        session->tim_loaded = true;
        session->residuals_ready = false;
        session->caches.clear();
        clear_fit_cache(*session);
    });
}

int pham_session_open_ephemeris(pham_session* session,
                                const char* override_name,
                                char* err,
                                size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        session->ephemeris = open_ephemeris_impl(*session, override_name);
        session->ephemeris_override =
            override_name != nullptr ? std::string(override_name) : std::string();
    });
}

int pham_session_compute_residuals(pham_session* session, char* err, size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        clear_fit_cache(*session);
        run_residuals(*session);
    });
}

uint32_t pham_session_num_toas(const pham_session* session)
{
    return session != nullptr ? static_cast<uint32_t>(session->tim.toas.size()) : 0U;
}

const char* pham_session_pulsar_name(const pham_session* session)
{
    return session != nullptr ? session->model.config().pulsar_name.c_str() : "";
}

const char* pham_session_toa_site(const pham_session* session, uint32_t index)
{
    if (session == nullptr || index >= session->tim.toas.size()) {
        return nullptr;
    }
    return session->tim.toas[index].observatory_id.c_str();
}

int pham_session_get_results(pham_session* session,
                             double* sat_mjd,
                             double* bat_mjd,
                             double* residual_seconds,
                             double* error_seconds,
                             double* freq_mhz,
                             int32_t* deleted,
                             char* err,
                             size_t err_len)
{
    if (session == nullptr || !session->residuals_ready
        || session->caches.size() != session->tim.toas.size()) {
        write_error(err,
                    err_len,
                    "residuals are not computed; call compute_residuals first");
        return 1;
    }
    for (std::size_t i = 0; i < session->tim.toas.size(); ++i) {
        const phametron::ToaInput& toa = session->tim.toas[i];
        const phametron::ToaCache& cache = session->caches[i];
        if (sat_mjd != nullptr) {
            sat_mjd[i] = static_cast<double>(toa.site_arrival_time.days);
        }
        if (bat_mjd != nullptr) {
            bat_mjd[i] = static_cast<double>(cache.barycentric_arrival_time.days);
        }
        if (residual_seconds != nullptr) {
            residual_seconds[i] = static_cast<double>(cache.residual.value);
        }
        if (error_seconds != nullptr) {
            error_seconds[i] = static_cast<double>(toa.toa_uncertainty_us) * 1.0e-6;
        }
        if (freq_mhz != nullptr) {
            freq_mhz[i] = toa.observing_frequency_mhz;
        }
        if (deleted != nullptr) {
            deleted[i] = toa.is_deleted ? 1 : 0;
        }
    }
    return 0;
}

uint32_t pham_session_num_parameters(const pham_session* session)
{
    return session != nullptr ? static_cast<uint32_t>(session->model.parameters().size())
                              : 0U;
}

const char* pham_session_parameter_name(const pham_session* session, uint32_t index)
{
    if (session == nullptr || index >= session->model.parameters().size()) {
        return nullptr;
    }
    auto it = session->model.parameters().begin();
    std::advance(it, index);
    return it->first.c_str();
}

int pham_session_get_parameter(const pham_session* session,
                               const char* name,
                               double* value,
                               double* uncertainty,
                               int32_t* fit_flag,
                               int32_t* is_set,
                               int32_t* is_fitted,
                               char* err,
                               size_t err_len)
{
    if (session == nullptr || name == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    const phametron::ParameterValue* parameter = session->model.find_parameter(name);
    if (parameter == nullptr) {
        write_error(err, err_len, std::string("unknown parameter '") + name + "'");
        return 1;
    }
    if (value != nullptr) {
        *value = static_cast<double>(parameter->value);
    }
    if (uncertainty != nullptr) {
        *uncertainty = static_cast<double>(parameter->uncertainty);
    }
    if (fit_flag != nullptr) {
        // ParameterValue::fit_flag is reserved for START/FINISH style bound
        // markers; the effective fit flag is derived from is_fitted /
        // is_global_fit (matching the .par 0/1/2 convention).
        *fit_flag = parameter->is_global_fit
                        ? 2
                        : (parameter->is_fitted ? 1 : parameter->fit_flag);
    }
    if (is_set != nullptr) {
        *is_set = parameter->is_set ? 1 : 0;
    }
    if (is_fitted != nullptr) {
        *is_fitted = parameter->is_fitted ? 1 : 0;
    }
    return 0;
}

int pham_session_set_parameter_value(pham_session* session,
                                     const char* name,
                                     double value,
                                     char* err,
                                     size_t err_len)
{
    if (session == nullptr || name == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        phametron::ParameterValue* parameter = session->model.find_parameter(name);
        if (parameter == nullptr) {
            PHAMETRON_THROW(InvalidArgument, "unknown parameter '{}'", name);
        }
        parameter->value = static_cast<phametron::long_double>(value);
        parameter->prefit_value = parameter->value;
        parameter->is_set = true;
        phametron::resolve_parameter_links(session->model);
        session->residuals_ready = false;
        clear_fit_cache(*session);
    });
}

int pham_session_set_parameter_fit_flag(pham_session* session,
                                        const char* name,
                                        int32_t fit_flag,
                                        char* err,
                                        size_t err_len)
{
    if (session == nullptr || name == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (fit_flag != 0 && fit_flag != 1 && fit_flag != 2) {
            PHAMETRON_THROW(InvalidArgument, "fit flag must be 0, 1 or 2");
        }
        phametron::ParameterValue* parameter = session->model.find_parameter(name);
        if (parameter == nullptr) {
            PHAMETRON_THROW(InvalidArgument, "unknown parameter '{}'", name);
        }
        parameter->fit_flag = fit_flag;
        parameter->is_fitted = fit_flag == 1;
        parameter->is_global_fit = fit_flag == 2;
        if (fit_flag != 0) {
            parameter->is_set = true;
        }
        session->residuals_ready = false;
        clear_fit_cache(*session);
    });
}

int pham_session_set_weighted_fit(pham_session* session,
                                  int32_t weighted,
                                  char* err,
                                  size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    session->model.config().weighted_fit = weighted != 0;
    session->residuals_ready = false;
    clear_fit_cache(*session);
    return 0;
}

void pham_session_clear_fit_flags(pham_session* session)
{
    if (session == nullptr) {
        return;
    }
    session->model.clear_fit_flags();
    session->residuals_ready = false;
    clear_fit_cache(*session);
}

int pham_session_set_toa_deleted(pham_session* session,
                                 uint32_t index,
                                 int32_t deleted,
                                 char* err,
                                 size_t err_len)
{
    if (session == nullptr || index >= session->tim.toas.size()) {
        write_error(err, err_len, "TOA index out of range");
        return 1;
    }
    session->tim.toas[index].is_deleted = deleted != 0;
    session->residuals_ready = false;
    clear_fit_cache(*session);
    return 0;
}

int pham_session_build_design(pham_session* session, char* err, size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] { build_design_impl(*session); });
}

int pham_session_design_shape(const pham_session* session,
                              uint32_t* nrows,
                              uint32_t* data_rows,
                              uint32_t* ncols)
{
    if (session == nullptr || !session->design.has_value()) {
        return 1;
    }
    const phametron::DesignMatrix& design = *session->design;
    if (nrows != nullptr) {
        *nrows = static_cast<uint32_t>(design.residuals.size());
    }
    if (data_rows != nullptr) {
        *data_rows = static_cast<uint32_t>(design.data_row_count());
    }
    if (ncols != nullptr) {
        *ncols = static_cast<uint32_t>(design.columns.size());
    }
    return 0;
}

const char* pham_session_design_label(const pham_session* session, uint32_t column)
{
    if (session == nullptr || column >= session->label_strings.size()) {
        return nullptr;
    }
    return session->label_strings[column].c_str();
}

int32_t pham_session_design_counter(const pham_session* session, uint32_t column)
{
    if (session == nullptr || column >= session->labels.size()) {
        return 0;
    }
    return session->labels[column].counter;
}

int pham_session_get_design_column(const pham_session* session,
                                   uint32_t column,
                                   double* values,
                                   uint32_t capacity,
                                   char* err,
                                   size_t err_len)
{
    if (session == nullptr || !session->design.has_value()
        || column >= session->design->columns.size()) {
        write_error(err, err_len, "design matrix not built or column out of range");
        return 1;
    }
    const std::vector<double>& source = session->design->columns[column].values;
    if (capacity < source.size() || values == nullptr) {
        write_error(err, err_len, "output buffer too small");
        return 1;
    }
    std::copy(source.begin(), source.end(), values);
    return 0;
}

int pham_session_get_design_residuals(const pham_session* session,
                                      double* values,
                                      uint32_t capacity,
                                      char* err,
                                      size_t err_len)
{
    if (session == nullptr || !session->design.has_value()) {
        write_error(err, err_len, "design matrix not built");
        return 1;
    }
    const std::vector<double>& source = session->design->residuals;
    if (capacity < source.size() || values == nullptr) {
        write_error(err, err_len, "output buffer too small");
        return 1;
    }
    std::copy(source.begin(), source.end(), values);
    return 0;
}

int pham_session_get_design_errors(const pham_session* session,
                                   double* values,
                                   uint32_t capacity,
                                   char* err,
                                   size_t err_len)
{
    if (session == nullptr || !session->design.has_value()) {
        write_error(err, err_len, "design matrix not built");
        return 1;
    }
    const std::vector<double>& source = session->design->errors;
    if (capacity < source.size() || values == nullptr) {
        write_error(err, err_len, "output buffer too small");
        return 1;
    }
    std::copy(source.begin(), source.end(), values);
    return 0;
}

int pham_session_fit(pham_session* session,
                     int32_t method,
                     int32_t rescale,
                     int32_t apply,
                     char* err,
                     size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->design.has_value()) {
            build_design_impl(*session);
        }
        const phametron::SolverKind kind =
            method == 1 ? phametron::SolverKind::Svd : phametron::SolverKind::Qr;
        const bool rescale_flag = rescale != 0;
        phametron::FitSolution solution;
        if (session->model.config().robust != 0) {
            solution =
                phametron::solve_least_squares_robust(*session->design,
                                                      rescale_flag,
                                                      kind,
                                                      session->model.config().robust);
        } else {
            solution =
                phametron::solve_least_squares(*session->design, rescale_flag, kind);
        }
        if (apply) {
            phametron::apply_parameter_updates(session->model,
                                               *session->design,
                                               solution);
            phametron::subtract_tn_poly(session->model,
                                        session->tim.toas,
                                        session->caches);
            session->solution = std::move(solution);
            // Refresh residuals at the updated parameters while keeping the
            // design matrix and solution available to the caller.
            run_residuals(*session);
        } else {
            session->solution = std::move(solution);
        }
    });
}

uint32_t pham_session_fit_nparams(const pham_session* session)
{
    return session != nullptr && session->solution.has_value()
               ? static_cast<uint32_t>(session->solution->updates.size())
               : 0U;
}

double pham_session_fit_chi_squared(const pham_session* session)
{
    return session != nullptr && session->solution.has_value()
               ? session->solution->chi_squared
               : 0.0;
}

double pham_session_fit_update(const pham_session* session, uint32_t index)
{
    if (session == nullptr || !session->solution.has_value()
        || index >= session->solution->updates.size()) {
        return 0.0;
    }
    return session->solution->updates[index];
}

double pham_session_fit_uncertainty(const pham_session* session, uint32_t index)
{
    if (session == nullptr || !session->solution.has_value()
        || index >= session->solution->uncertainties.size()) {
        return 0.0;
    }
    return session->solution->uncertainties[index];
}

int pham_session_get_covariance(const pham_session* session,
                                double* values,
                                uint32_t capacity,
                                char* err,
                                size_t err_len)
{
    if (session == nullptr || !session->solution.has_value()
        || session->solution->covariance.empty()) {
        write_error(err, err_len, "fit solution has no covariance matrix");
        return 1;
    }
    const std::size_t n = session->solution->nparams;
    const std::vector<double>& source = session->solution->covariance;
    if (capacity < source.size() || values == nullptr) {
        write_error(err, err_len, "output buffer too small");
        return 1;
    }
    std::copy(source.begin(), source.end(), values);
    (void)n;
    return 0;
}

int pham_session_write_par(const pham_session* session,
                           const char* path,
                           char* err,
                           size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        std::map<std::string, double> uncertainties;
        for (const auto& [name, parameter] : session->model.parameters()) {
            if ((parameter.is_fitted || parameter.is_global_fit)
                && parameter.uncertainty > 0) {
                uncertainties[name] = static_cast<double>(parameter.uncertainty);
            }
        }
        phametron::write_par_file(session->model,
                                  path,
                                  uncertainties,
                                  session->tim_loaded ? &session->tim.toas : nullptr);
    });
}

int pham_session_write_residuals(const pham_session* session,
                                 const char* path,
                                 int32_t classic_residuals_dat,
                                 char* err,
                                 size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    if (!session->residuals_ready || session->caches.size() != session->tim.toas.size()) {
        write_error(err, err_len, "residuals are not computed");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (classic_residuals_dat != 0) {
            phametron::write_residuals_file(session->tim.toas,
                                            session->caches,
                                            session->model.numeric_or("PEPOCH", 0.0L),
                                            path);
        } else {
            phametron::write_resid_file(session->tim.toas, session->caches, path);
        }
    });
}

int pham_session_write_tim(const pham_session* session,
                           const char* path,
                           char* err,
                           size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    if (!session->tim_loaded) {
        write_error(err, err_len, "no TOA file loaded");
        return 1;
    }
    return guarded(err, err_len, [&] {
        phametron::write_tim_file(session->tim.toas,
                                  path,
                                  session->model.config().weighted_fit,
                                  session->model.noise(),
                                  &session->model);
    });
}

int pham_session_write_side_outputs(const pham_session* session,
                                    char* err,
                                    size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        phametron::write_parameter_table_outputs(session->model);
    });
}

} // extern "C"
