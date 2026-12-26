// C ABI for the Python bindings — see phametron_capi.h.

#include "phametron_capi.h"

#include "internal/log_macros.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/auto_dm.hpp"
#include "phametron/fit/average_data.hpp"
#include "phametron/fit/dm.hpp"
#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/fit_labels.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/output_files.hpp"
#include "phametron/fit/stridefit.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/residual_file.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/model/update_epoch.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/plugin/plugin_manager.hpp"
#include "phametron/predict/chebyshev.hpp"
#include "phametron/predict/polyco.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#if !defined(_WIN32)
#include <unistd.h>
#endif

#ifndef PHAMETRON_VERSION_STR
#define PHAMETRON_VERSION_STR "0.1.0"
#endif

struct pham_session {
    phametron::TimingModel model;
    phametron::TimFile tim;
    std::vector<phametron::ToaCache> caches;
    std::unique_ptr<phametron::Ephemeris> ephemeris;
    std::string ephemeris_override;
    std::string par_path;
    std::string tim_path;
    bool par_loaded = false;
    bool tim_loaded = false;
    bool residuals_ready = false;
    std::optional<phametron::DesignMatrix> design;
    std::optional<phametron::FitSolution> solution;
    std::vector<phametron::FitColumnLabel> labels;
    std::vector<std::string> label_strings;
    std::vector<long double> prefit_residual_seconds;
    bool prefit_ready = false;
};

struct pham_global_session {
    struct PulsarEntry {
        std::string par_path;
        std::string tim_path;
        phametron::TimingModel model;
        phametron::TimFile tim;
        std::vector<phametron::ToaCache> caches;
        std::optional<phametron::DesignMatrix> design;
    };
    std::vector<PulsarEntry> pulsars;
    std::string global_par_path;
    bool residuals_ready = false;
    std::unique_ptr<phametron::Ephemeris> ephemeris;
    std::optional<phametron::GlobalFitSolution> solution;
    std::vector<std::string> fit_labels;
    std::vector<int32_t> fit_global_flags;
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


std::string upper_ascii(std::string text)
{
    for (char& c : text) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return text;
}

std::map<std::string, double> fitted_uncertainties(const phametron::TimingModel& model)
{
    std::map<std::string, double> uncertainties;
    for (const auto& [name, parameter] : model.parameters()) {
        if ((parameter.is_fitted || parameter.is_global_fit)
            && parameter.uncertainty > 0) {
            uncertainties[name] = static_cast<double>(parameter.uncertainty);
        }
    }
    return uncertainties;
}

void invalidate_toa_state(pham_session& session)
{
    session.residuals_ready = false;
    session.caches.clear();
    session.prefit_ready = false;
    session.prefit_residual_seconds.clear();
    clear_fit_cache(session);
}

void capture_prefit(pham_session& session)
{
    session.prefit_residual_seconds.resize(session.caches.size());
    for (std::size_t i = 0; i < session.caches.size(); ++i) {
        session.prefit_residual_seconds[i] = session.caches[i].residual.value;
    }
    session.prefit_ready = true;
}

phametron::PluginFitInfo make_session_fit_snapshot(const pham_session& session)
{
    phametron::PluginFitInfo info;
    if (!session.design.has_value() || !session.solution.has_value()) {
        return info;
    }
    const phametron::DesignMatrix& design = *session.design;
    const phametron::FitSolution& solution = *session.solution;
    info.n_params = static_cast<uint32_t>(design.columns.size());
    info.n_fit = static_cast<uint32_t>(design.data_row_count());
    const std::size_t nrows = design.residuals.size();
    info.n_free = nrows >= design.columns.size()
                      ? static_cast<uint32_t>(nrows - design.columns.size())
                      : 0;
    info.n_global = 0;
    info.chisq = solution.chi_squared;
    info.covariance = solution.covariance;
    info.labels.reserve(design.columns.size());
    for (std::size_t i = 0; i < design.columns.size(); ++i) {
        const phametron::FitColumnLabel label = phametron::fit_column_label(design, i);
        info.labels.push_back(phametron::reference_display_label(session.model,
                                                                 label.label,
                                                                 label.counter));
    }
    return info;
}

void refresh_session_labels(pham_session& session)
{
    session.labels.clear();
    session.label_strings.clear();
    if (!session.design.has_value()) {
        return;
    }
    for (std::size_t j = 0; j < session.design->columns.size(); ++j) {
        session.labels.push_back(phametron::fit_column_label(*session.design, j));
        session.label_strings.push_back(session.labels.back().label);
    }
}

phametron::PluginDataset
make_plugin_dataset(const phametron::TimingModel& model,
                    const phametron::TimFile& tim,
                    const std::vector<phametron::ToaCache>& caches,
                    const std::vector<long double>* prefit_residual_seconds)
{
    phametron::PluginDataset dataset;
    dataset.pulsar_name = model.config().pulsar_name;
    const std::size_t n = tim.toas.size();

    // Base snapshot (ABI v1 core arrays).
    dataset.sat_mjd.resize(n);
    dataset.bat_mjd.assign(n, 0.0);
    dataset.residual_seconds.assign(n, 0.0);
    dataset.error_seconds.resize(n);
    dataset.freq_mhz.resize(n);
    dataset.deleted.resize(n);
    dataset.sites.resize(n);

    // Extended snapshot arrays (all sized to n; the manager exposes each as a
    // pointer only when its size matches the dataset).
    dataset.sat_mjd_ld.resize(n);
    dataset.bat_mjd_ld.resize(n);
    dataset.bbat_mjd_ld.resize(n);
    dataset.pet_mjd_ld.resize(n);
    dataset.torb_seconds_ld.resize(n);
    dataset.residual_seconds_ld.resize(n);
    dataset.residualtn_seconds_ld.resize(n);
    dataset.phase_cycles.resize(n);
    dataset.tt_tb_correction_seconds_ld.resize(n);
    dataset.ut1_correction_seconds_ld.resize(n);
    dataset.roemer_seconds_ld.resize(n);
    dataset.pulse_number.resize(n);
    dataset.prefit_residual_seconds_ld.assign(n, 0.0L);
    if (prefit_residual_seconds != nullptr && prefit_residual_seconds->size() == n) {
        dataset.prefit_residual_seconds_ld = *prefit_residual_seconds;
    }
    dataset.archive.resize(n);
    dataset.flag_offsets.reserve(n + 1);
    dataset.flag_offsets.push_back(0);
    dataset.clock_step_offsets.reserve(n + 1);
    dataset.clock_step_offsets.push_back(0);
    dataset.clock_correction_seconds.resize(n);
    dataset.error_us.resize(n);
    dataset.freq_ssb_hz.resize(n);
    dataset.einstein_rate.resize(n);
    dataset.shapiro_sun_seconds.resize(n);
    dataset.shapiro_planet_seconds.assign(n * 5, 0.0);
    dataset.troposphere_seconds.resize(n);
    dataset.tdis1_seconds.resize(n);
    dataset.tdis2_seconds.resize(n);
    dataset.spherical_solar_wind.resize(n);
    dataset.average_residual_seconds.resize(n);
    dataset.average_error_seconds.resize(n);
    dataset.earth_ssb.assign(n * 3, 0.0);
    dataset.earth_ssb_velocity.assign(n * 3, 0.0);
    dataset.sun_ssb.assign(n * 3, 0.0);
    dataset.sun_earth.assign(n * 3, 0.0);
    dataset.observatory_earth.assign(n * 3, 0.0);
    dataset.site_velocity.assign(n * 3, 0.0);
    dataset.zenith.assign(n * 3, 0.0);
    dataset.psr_position.assign(n * 3, 0.0);

    for (std::size_t i = 0; i < n; ++i) {
        const phametron::ToaInput& toa = tim.toas[i];
        dataset.sat_mjd[i] = static_cast<double>(toa.site_arrival_time.days);
        dataset.sat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.bat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.bbat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.pet_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.archive[i] = toa.source_archive;
        for (const phametron::ToaFlag& flag : toa.flags) {
            std::string name = flag.name;
            if (name.empty() || name[0] != '-') {
                name = "-" + name;
            }
            dataset.flag_names.push_back(std::move(name));
            dataset.flag_values.push_back(flag.value);
        }
        dataset.flag_offsets.push_back(
            static_cast<std::uint32_t>(dataset.flag_names.size()));
        if (i < caches.size()) {
            const phametron::ToaCache& cache = caches[i];
            dataset.bat_mjd[i] = static_cast<double>(cache.barycentric_arrival_time.days);
            dataset.residual_seconds[i] = static_cast<double>(cache.residual.value);
            dataset.bat_mjd_ld[i] = cache.bat_before_shklovskii.days;
            dataset.bbat_mjd_ld[i] = cache.barycentric_arrival_time.days;
            dataset.torb_seconds_ld[i] = cache.binary_delay_seconds;
            dataset.pet_mjd_ld[i] =
                cache.barycentric_arrival_time.days
                - cache.binary_delay_seconds / static_cast<long double>(86400.0);
            dataset.residual_seconds_ld[i] = cache.residual.value;
            dataset.residualtn_seconds_ld[i] = cache.residualtn_seconds;
            dataset.phase_cycles[i] = cache.phase_cycles;
            dataset.tt_tb_correction_seconds_ld[i] = cache.tt_tb_correction_seconds;
            dataset.ut1_correction_seconds_ld[i] =
                static_cast<long double>(cache.ut1_correction_seconds);
            dataset.roemer_seconds_ld[i] = static_cast<long double>(cache.roemer_seconds);
            dataset.pulse_number[i] = cache.pulse_number;
            dataset.clock_correction_seconds[i] = cache.clock_correction_seconds;
            for (const phametron::ToaClockStep& step : cache.clock_steps) {
                dataset.clock_step_corrections.push_back(step.correction);
                dataset.clock_step_corrects_to.push_back(step.corrects_to);
            }
            dataset.clock_step_offsets.push_back(
                static_cast<std::uint32_t>(dataset.clock_step_corrections.size()));
            dataset.freq_ssb_hz[i] = cache.freq_ssb_hz;
            dataset.einstein_rate[i] = cache.einstein_rate;
            dataset.shapiro_sun_seconds[i] = cache.shapiro_sun_seconds;
            for (int k = 0; k < 5; ++k) {
                dataset.shapiro_planet_seconds[i * 5 + static_cast<std::size_t>(k)] =
                    cache.shapiro_planet_seconds[k];
            }
            dataset.troposphere_seconds[i] = cache.troposphere_seconds;
            dataset.tdis1_seconds[i] = cache.tdis1_seconds;
            dataset.tdis2_seconds[i] = cache.tdis2_seconds;
            dataset.spherical_solar_wind[i] = cache.spherical_solar_wind;
            dataset.average_residual_seconds[i] = cache.average_residual_seconds;
            dataset.average_error_seconds[i] = cache.average_error_seconds;
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t j = i * 3 + k;
                dataset.earth_ssb[j] = cache.earth_ssb[k];
                dataset.earth_ssb_velocity[j] = cache.earth_ssb_velocity[k];
                dataset.sun_ssb[j] = cache.sun_ssb[k];
                dataset.sun_earth[j] = cache.sun_earth[k];
                dataset.observatory_earth[j] = cache.observatory_earth[k];
                dataset.site_velocity[j] = cache.site_velocity[k];
                dataset.zenith[j] = cache.zenith[k];
                dataset.psr_position[j] = cache.psr_position[k];
            }
        } else {
            dataset.clock_step_offsets.push_back(
                static_cast<std::uint32_t>(dataset.clock_step_corrections.size()));
        }
        dataset.error_seconds[i] = toa.toa_uncertainty_us * 1.0e-6;
        dataset.error_us[i] = toa.toa_uncertainty_us;
        dataset.freq_mhz[i] = toa.observing_frequency_mhz;
        dataset.deleted[i] = toa.is_deleted ? 1 : 0;
        dataset.sites[i] = toa.observatory_id;
    }

    // TempoNest fitted realisations/errors (exposed only when sized to the
    // TOA sequence; squared accumulators are square-rooted like t2fit_postfit).
    const phametron::NoiseParameters& noise = model.noise();
    auto copy_if_sized = [n](const std::vector<double>& source,
                             std::vector<double>& target,
                             bool sqrt_values = false) {
        target.assign(n, 0.0);
        if (source.size() != n) {
            return;
        }
        for (std::size_t i = 0; i < n; ++i) {
            target[i] = sqrt_values ? std::sqrt(std::max(0.0, source[i])) : source[i];
        }
    };
    copy_if_sized(noise.tn_red_signal, dataset.tn_red_signal);
    copy_if_sized(noise.tn_dm_signal, dataset.tn_dm_signal);
    copy_if_sized(noise.tn_chrom_signal, dataset.tn_chrom_signal);
    copy_if_sized(noise.swgp_signal, dataset.swgp_signal);
    copy_if_sized(noise.tn_white_signal, dataset.tn_white_signal);
    copy_if_sized(noise.tn_red_err_sq, dataset.tn_red_err, true);
    copy_if_sized(noise.tn_dm_err_sq, dataset.tn_dm_err, true);
    copy_if_sized(noise.tn_chrom_err_sq, dataset.tn_chrom_err, true);
    copy_if_sized(noise.swgp_err_sq, dataset.swgp_err, true);
    copy_if_sized(noise.tn_white_err_sq, dataset.tn_white_err, true);

    // Host callbacks: parameter lookup, model-level sky state and design
    // matrix derivatives (general2's d_<param> token).
    dataset.get_parameter = [&model](const std::string& raw,
                                     phametron::PluginParameter& out) {
        const std::string name = upper_ascii(raw);
        const phametron::ParameterValue* parameter = model.find_parameter(name);
        if (parameter == nullptr) {
            return false;
        }
        out.value = parameter->value;
        out.uncertainty = static_cast<double>(parameter->uncertainty);
        out.is_set = parameter->is_set;
        out.fit_flag = parameter->fit_flag;
        return true;
    };
    dataset.get_pulsar_state = [&model](double position[3], double velocity[3]) {
        const phametron::PulsarSkyState sky = phametron::compute_sky_state(model);
        for (int k = 0; k < 3; ++k) {
            position[k] = sky.position[k];
            velocity[k] = sky.velocity[k];
        }
    };
    dataset.get_derivative = [&model, &tim, &caches](std::uint32_t toa_index,
                                                     const std::string& raw,
                                                     double& value) -> bool {
        if (toa_index >= tim.toas.size() || toa_index >= caches.size()) {
            return false;
        }
        const std::string name = upper_ascii(raw);
        const phametron::ToaInput& toa = tim.toas[toa_index];
        const phametron::ToaCache& cache = caches[toa_index];
        const double x_days = static_cast<double>(cache.barycentric_arrival_time.days
                                                  - model.numeric_or("PEPOCH", 0.0L));
        const phametron::ColumnContext ctx{ model, toa, cache, name, toa_index, x_days };
        try {
            value = phametron::fit_column_value(phametron::fit_column_family(name), ctx);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.write_tim_with_flag =
        [&model, &tim](const std::string& path,
                       const std::string& flag_name,
                       const std::vector<std::optional<std::string>>& values,
                       const std::string& remove_flag) -> bool {
        std::string normalized_flag = flag_name;
        if (!normalized_flag.empty() && normalized_flag[0] == '-') {
            normalized_flag.erase(0, 1);
        }
        std::string normalized_remove = remove_flag;
        if (!normalized_remove.empty() && normalized_remove[0] == '-') {
            normalized_remove.erase(0, 1);
        }
        std::vector<phametron::ToaInput> toas = tim.toas;
        for (std::size_t i = 0; i < toas.size(); ++i) {
            if (!normalized_remove.empty()) {
                auto& flags = toas[i].flags;
                flags.erase(
                    std::remove_if(flags.begin(),
                                   flags.end(),
                                   [&normalized_remove](const phametron::ToaFlag& flag) {
                                       return flag.name == normalized_remove;
                                   }),
                    flags.end());
            }
            if (i < values.size() && values[i].has_value() && !normalized_flag.empty()) {
                bool replaced = false;
                for (phametron::ToaFlag& flag : toas[i].flags) {
                    if (flag.name == normalized_flag) {
                        flag.value = *values[i];
                        replaced = true;
                        break;
                    }
                }
                if (!replaced) {
                    toas[i].flags.push_back(
                        phametron::ToaFlag{ normalized_flag, *values[i] });
                }
            }
        }
        try {
            phametron::write_tim_file(toas,
                                      path,
                                      model.config().weighted_fit,
                                      model.noise(),
                                      &model);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.write_tim_edited =
        [&model, &tim](const std::string& path,
                       const std::vector<int32_t>& deleted_override,
                       const std::vector<phametron::PluginTimFlagEdit>& edits,
                       const std::vector<std::string>& remove_flags) -> bool {
        auto strip_dash = [](std::string value) {
            if (!value.empty() && value[0] == '-') {
                value.erase(0, 1);
            }
            return value;
        };
        std::vector<phametron::ToaInput> toas = tim.toas;
        if (!deleted_override.empty()) {
            if (deleted_override.size() != toas.size()) {
                return false;
            }
            for (std::size_t i = 0; i < toas.size(); ++i) {
                toas[i].is_deleted = deleted_override[i] != 0;
            }
        }
        auto erase_flag = [](phametron::ToaInput& toa, const std::string& name) {
            auto& flags = toa.flags;
            flags.erase(std::remove_if(flags.begin(),
                                       flags.end(),
                                       [&name](const phametron::ToaFlag& flag) {
                                           return flag.name == name;
                                       }),
                        flags.end());
        };
        std::vector<std::string> remove_names;
        remove_names.reserve(remove_flags.size());
        for (const std::string& name : remove_flags) {
            remove_names.push_back(strip_dash(name));
        }
        std::vector<std::string> edit_names;
        edit_names.reserve(edits.size());
        for (const phametron::PluginTimFlagEdit& edit : edits) {
            edit_names.push_back(strip_dash(edit.flag_name));
        }
        for (std::size_t i = 0; i < toas.size(); ++i) {
            for (const std::string& name : remove_names) {
                if (!name.empty()) {
                    erase_flag(toas[i], name);
                }
            }
            for (std::size_t e = 0; e < edits.size(); ++e) {
                const std::string& name = edit_names[e];
                if (name.empty()) {
                    continue;
                }
                if (edits[e].remove_existing) {
                    erase_flag(toas[i], name);
                }
                if (i >= edits[e].values.size() || !edits[e].values[i].has_value()) {
                    continue;
                }
                const std::string& value = *edits[e].values[i];
                if (value.empty()) {
                    erase_flag(toas[i], name);
                    continue;
                }
                bool replaced = false;
                for (phametron::ToaFlag& flag : toas[i].flags) {
                    if (flag.name == name) {
                        flag.value = value;
                        replaced = true;
                        break;
                    }
                }
                if (!replaced) {
                    toas[i].flags.push_back(phametron::ToaFlag{ name, value });
                }
            }
        }
        try {
            phametron::write_tim_file(toas,
                                      path,
                                      model.config().weighted_fit,
                                      model.noise(),
                                      &model);
            return true;
        } catch (...) {
            return false;
        }
    };
    return dataset;
}

void copy_snapshot_data(phametron::PluginDataset& dst,
                        const phametron::PluginDataset& src)
{
    auto copy_vec = [](auto& target, const auto& source) {
        if (target.size() == source.size()) {
            std::copy(source.begin(), source.end(), target.begin());
        } else {
            target = source;
        }
    };
    copy_vec(dst.sat_mjd, src.sat_mjd);
    copy_vec(dst.bat_mjd, src.bat_mjd);
    copy_vec(dst.residual_seconds, src.residual_seconds);
    copy_vec(dst.error_seconds, src.error_seconds);
    copy_vec(dst.freq_mhz, src.freq_mhz);
    copy_vec(dst.deleted, src.deleted);
    copy_vec(dst.sat_mjd_ld, src.sat_mjd_ld);
    copy_vec(dst.bat_mjd_ld, src.bat_mjd_ld);
    copy_vec(dst.bbat_mjd_ld, src.bbat_mjd_ld);
    copy_vec(dst.pet_mjd_ld, src.pet_mjd_ld);
    copy_vec(dst.torb_seconds_ld, src.torb_seconds_ld);
    copy_vec(dst.residual_seconds_ld, src.residual_seconds_ld);
    copy_vec(dst.prefit_residual_seconds_ld, src.prefit_residual_seconds_ld);
    copy_vec(dst.residualtn_seconds_ld, src.residualtn_seconds_ld);
    copy_vec(dst.phase_cycles, src.phase_cycles);
    copy_vec(dst.tt_tb_correction_seconds_ld, src.tt_tb_correction_seconds_ld);
    copy_vec(dst.ut1_correction_seconds_ld, src.ut1_correction_seconds_ld);
    copy_vec(dst.roemer_seconds_ld, src.roemer_seconds_ld);
    copy_vec(dst.pulse_number, src.pulse_number);
    copy_vec(dst.clock_correction_seconds, src.clock_correction_seconds);
    copy_vec(dst.error_us, src.error_us);
    copy_vec(dst.freq_ssb_hz, src.freq_ssb_hz);
    copy_vec(dst.einstein_rate, src.einstein_rate);
    copy_vec(dst.shapiro_sun_seconds, src.shapiro_sun_seconds);
    copy_vec(dst.shapiro_planet_seconds, src.shapiro_planet_seconds);
    copy_vec(dst.troposphere_seconds, src.troposphere_seconds);
    copy_vec(dst.tdis1_seconds, src.tdis1_seconds);
    copy_vec(dst.tdis2_seconds, src.tdis2_seconds);
    copy_vec(dst.spherical_solar_wind, src.spherical_solar_wind);
    copy_vec(dst.average_residual_seconds, src.average_residual_seconds);
    copy_vec(dst.average_error_seconds, src.average_error_seconds);
    copy_vec(dst.earth_ssb, src.earth_ssb);
    copy_vec(dst.earth_ssb_velocity, src.earth_ssb_velocity);
    copy_vec(dst.sun_ssb, src.sun_ssb);
    copy_vec(dst.sun_earth, src.sun_earth);
    copy_vec(dst.observatory_earth, src.observatory_earth);
    copy_vec(dst.site_velocity, src.site_velocity);
    copy_vec(dst.zenith, src.zenith);
    copy_vec(dst.psr_position, src.psr_position);
    copy_vec(dst.tn_red_signal, src.tn_red_signal);
    copy_vec(dst.tn_dm_signal, src.tn_dm_signal);
    copy_vec(dst.tn_chrom_signal, src.tn_chrom_signal);
    copy_vec(dst.swgp_signal, src.swgp_signal);
    copy_vec(dst.tn_white_signal, src.tn_white_signal);
    copy_vec(dst.tn_red_err, src.tn_red_err);
    copy_vec(dst.tn_dm_err, src.tn_dm_err);
    copy_vec(dst.tn_chrom_err, src.tn_chrom_err);
    copy_vec(dst.swgp_err, src.swgp_err);
    copy_vec(dst.tn_white_err, src.tn_white_err);
}


void run_plugin_impl(pham_session& session,
                     const std::string& name,
                     const std::string& output_dir,
                     const std::vector<std::string>& args,
                     const std::vector<std::string>& plugin_dirs)
{
    if (!session.par_loaded) {
        PHAMETRON_THROW(InvalidState, "no parameter file loaded (call load_par first)");
    }
    if (!session.tim_loaded) {
        PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
    }
    if (!session.residuals_ready) {
        run_residuals(session);
    }
    if (!session.prefit_ready) {
        capture_prefit(session);
    }
    phametron::PluginManager manager;
    for (const std::string& directory : plugin_dirs) {
        manager.add_search_path(directory);
    }
    manager.discover();
    phametron::PluginDataset dataset = make_plugin_dataset(
        session.model,
        session.tim,
        session.caches,
        session.prefit_ready ? &session.prefit_residual_seconds : nullptr);
    dataset.args = args;
    if (session.design.has_value() && session.solution.has_value()) {
        dataset.fit = make_session_fit_snapshot(session);
    }
    dataset.write_par = [&session](const std::string& path) -> bool {
        try {
            phametron::write_par_file(session.model,
                                      path,
                                      fitted_uncertainties(session.model),
                                      &session.tim.toas);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.average_data_stride =
        [&session](const phametron::PluginAverageDataRequest& request,
                   phametron::PluginAverageDataResult& out) -> bool {
        try {
            phametron::AverageDataStrideRequest converted;
            converted.mjd1 = request.mjd1;
            converted.mjd2 = request.mjd2;
            converted.fit_f0 = request.fit_f0;
            converted.stride_index = request.stride_index;
            converted.par_path =
                request.par_path.empty() ? session.par_path : request.par_path;
            converted.tim_path =
                request.tim_path.empty() ? session.tim_path : request.tim_path;
            converted.output_dir = request.output_dir.empty() ? "." : request.output_dir;
            converted.add_flags = request.add_flags;
            const phametron::AverageDataStrideResult result =
                phametron::run_average_data_stride(converted);
            out.sat_mjd = result.sat_mjd;
            out.freq_mhz = result.freq_mhz;
            out.error_us = result.error_us;
            out.nfit = result.nfit;
            out.site = result.site;
            out.flag_values = result.flag_values;
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.set_parameter_value = [&session](const std::string& parameter_name,
                                             double value) -> bool {
        phametron::ParameterValue* parameter =
            session.model.find_parameter(parameter_name);
        if (parameter == nullptr) {
            parameter = session.model.find_parameter(upper_ascii(parameter_name));
        }
        if (parameter == nullptr) {
            return false;
        }
        parameter->value = static_cast<long double>(value);
        parameter->is_set = true;
        phametron::resolve_parameter_links(session.model);
        return true;
    };
    dataset.set_parameter_fitted = [&session](const std::string& parameter_name,
                                              bool fitted) -> bool {
        phametron::ParameterValue* parameter =
            session.model.find_parameter(parameter_name);
        if (parameter == nullptr) {
            parameter = session.model.find_parameter(upper_ascii(parameter_name));
        }
        if (parameter == nullptr) {
            phametron::ParameterValue created;
            created.name = upper_ascii(parameter_name);
            created.value = 0.0L;
            created.prefit_value = 0.0L;
            created.is_set = true;
            session.model.set_parameter(std::move(created));
            parameter = session.model.find_parameter(upper_ascii(parameter_name));
        }
        if (parameter == nullptr) {
            return false;
        }
        parameter->is_set = true;
        parameter->is_fitted = fitted;
        parameter->fit_flag = fitted ? 1 : 0;
        return true;
    };
    dataset.set_weighted_fit = [&session](bool weighted) -> bool {
        session.model.config().weighted_fit = weighted;
        return true;
    };
    dataset.scale_toa_errors = [&dataset, &session](double factor) -> bool {
        if (!(factor > 0.0)) {
            return false;
        }
        for (std::size_t i = 0; i < session.tim.toas.size(); ++i) {
            phametron::ToaInput& toa = session.tim.toas[i];
            toa.toa_uncertainty_us *= factor;
            toa.parse_efac *= factor;
            if (i < dataset.error_seconds.size()) {
                dataset.error_seconds[i] *= factor;
            }
            if (i < dataset.error_us.size()) {
                dataset.error_us[i] *= factor;
            }
        }
        return true;
    };
    dataset.recompute_residuals = [&dataset, &session](const int32_t* deleted_override,
                                                       uint32_t n_toas) -> bool {
        const std::size_t n = session.tim.toas.size();
        if (deleted_override != nullptr && n_toas != n) {
            return false;
        }
        std::vector<char> saved_deleted(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            saved_deleted[i] = session.tim.toas[i].is_deleted ? 1 : 0;
        }
        auto restore_deleted = [&]() {
            for (std::size_t i = 0; i < n; ++i) {
                session.tim.toas[i].is_deleted = saved_deleted[i] != 0;
            }
        };
        try {
            if (deleted_override != nullptr) {
                for (std::size_t i = 0; i < n; ++i) {
                    session.tim.toas[i].is_deleted = deleted_override[i] != 0;
                }
            }
            ensure_ephemeris(session);
            session.caches = phametron::compute_residuals(session.model,
                                                          session.tim.toas,
                                                          session.ephemeris.get());
            restore_deleted();
            phametron::PluginDataset fresh = make_plugin_dataset(
                session.model,
                session.tim,
                session.caches,
                session.prefit_ready ? &session.prefit_residual_seconds : nullptr);
            copy_snapshot_data(dataset, fresh);
            session.residuals_ready = true;
            return true;
        } catch (...) {
            restore_deleted();
            return false;
        }
    };
    dataset.get_source_paths = [&session](const char** par_out, const char** tim_out) {
        if (par_out != nullptr) {
            *par_out = session.par_path.empty() ? nullptr : session.par_path.c_str();
        }
        if (tim_out != nullptr) {
            *tim_out = session.tim_path.empty() ? nullptr : session.tim_path.c_str();
        }
    };
    dataset.apply_dm_stride = [&session](const phametron::PluginDmRequest& request,
                                         phametron::PluginDmResult& out) -> bool {
        try {
            phametron::DmStrideRequest converted;
            converted.mjd1 = request.mjd1;
            converted.mjd2 = request.mjd2;
            converted.fit_f0 = request.fit_f0;
            converted.stride_index = request.stride_index;
            converted.par_path =
                request.par_path.empty() ? session.par_path : request.par_path;
            converted.tim_path =
                request.tim_path.empty() ? session.tim_path : request.tim_path;
            const phametron::DmStrideResult result = phametron::run_dm_stride(converted);
            out.nfit = result.nfit;
            out.epoch_mjd = result.epoch_mjd;
            out.dm = result.dm;
            out.dm_error = result.dm_error;
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.apply_stridefit =
        [&session](const phametron::PluginStrideFitRequest& request) -> bool {
        try {
            phametron::StrideFitRequest converted;
            converted.start = request.start;
            converted.end = request.end;
            converted.dt = request.dt;
            converted.width = request.width;
            converted.delta = request.delta;
            converted.delta_correct_epoch = request.delta_correct_epoch;
            converted.write_pars = request.write_pars;
            converted.par_path =
                request.par_path.empty() ? session.par_path : request.par_path;
            converted.tim_path =
                request.tim_path.empty() ? session.tim_path : request.tim_path;
            converted.output_dir = request.output_dir.empty() ? "." : request.output_dir;
            converted.params = request.params;
            phametron::run_stridefit(converted);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.apply_auto_dm = [&session](double dm_dt,
                                       double cm_dt,
                                       int32_t mode,
                                       const std::string& path) -> bool {
        try {
            phametron::configure_auto_dm(session.model,
                                         session.tim.toas,
                                         session.caches,
                                         dm_dt,
                                         cm_dt,
                                         static_cast<int>(mode));
            phametron::write_par_file(session.model,
                                      path,
                                      fitted_uncertainties(session.model),
                                      &session.tim.toas);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.refit = [&dataset, &session](const int32_t* deleted_override,
                                         uint32_t n_toas) -> bool {
        const std::size_t n = session.tim.toas.size();
        if (deleted_override != nullptr && n_toas != n) {
            return false;
        }
        std::vector<char> saved_deleted(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            saved_deleted[i] = session.tim.toas[i].is_deleted ? 1 : 0;
        }
        auto restore_deleted = [&]() {
            for (std::size_t i = 0; i < n; ++i) {
                session.tim.toas[i].is_deleted = saved_deleted[i] != 0;
            }
        };
        try {
            if (deleted_override != nullptr) {
                for (std::size_t i = 0; i < n; ++i) {
                    session.tim.toas[i].is_deleted = deleted_override[i] != 0;
                }
            }
            ensure_ephemeris(session);
            session.caches = phametron::compute_residuals(session.model,
                                                          session.tim.toas,
                                                          session.ephemeris.get());
            const phametron::DesignMatrix design =
                phametron::build_design_matrix(session.model,
                                               session.tim.toas,
                                               session.caches);
            const bool rescale = !session.model.config().weighted_fit;
            const phametron::FitSolution solution =
                session.model.config().robust != 0
                    ? phametron::solve_least_squares_robust(design,
                                                            rescale,
                                                            phametron::SolverKind::Qr,
                                                            session.model.config().robust)
                    : phametron::solve_least_squares(design,
                                                     rescale,
                                                     phametron::SolverKind::Qr);
            phametron::apply_parameter_updates(session.model, design, solution, false);
            phametron::subtract_tn_poly(session.model,
                                        session.tim.toas,
                                        session.caches,
                                        false);
            restore_deleted();
            session.caches = phametron::compute_residuals(session.model,
                                                          session.tim.toas,
                                                          session.ephemeris.get());
            session.design = design;
            session.solution = solution;
            refresh_session_labels(session);
            session.residuals_ready = true;
            phametron::PluginDataset fresh = make_plugin_dataset(
                session.model,
                session.tim,
                session.caches,
                session.prefit_ready ? &session.prefit_residual_seconds : nullptr);
            copy_snapshot_data(dataset, fresh);
            dataset.fit = make_session_fit_snapshot(session);
            return true;
        } catch (...) {
            restore_deleted();
            return false;
        }
    };
    manager.run(name, dataset, output_dir.empty() ? std::string(".") : output_dir);
}

std::string json_escape(const std::string& text)
{
    std::string out;
    out.reserve(text.size() + 8);
    for (unsigned char c : text) {
        switch (c) {
        case '\"':
            out += "\\\"";
            break;
        case '\\':
            out += "\\\\";
            break;
        case '\n':
            out += "\\n";
            break;
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (c < 0x20) {
                char buf[8];
                std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                out += buf;
            } else {
                out.push_back(static_cast<char>(c));
            }
        }
    }
    return out;
}

std::string list_plugins_json_impl(const std::vector<std::string>& plugin_dirs)
{
    phametron::PluginManager manager;
    for (const std::string& directory : plugin_dirs) {
        manager.add_search_path(directory);
    }
    manager.discover();
    const std::vector<phametron::PluginInfo> plugins = manager.list();
    std::ostringstream out;
    out << "[";
    for (std::size_t i = 0; i < plugins.size(); ++i) {
        const phametron::PluginInfo& info = plugins[i];
        if (i != 0) {
            out << ",";
        }
        out << "{\"name\":\"" << json_escape(info.name) << "\",\"version\":\""
            << json_escape(info.version) << "\",\"description\":\""
            << json_escape(info.description) << "\",\"path\":\"" << json_escape(info.path)
            << "\",\"builtin\":" << (info.builtin ? "true" : "false") << "}";
    }
    out << "]";
    return out.str();
}

std::vector<std::string> c_string_vector(const char* const* values, uint32_t count)
{
    std::vector<std::string> result;
    result.reserve(count);
    for (uint32_t i = 0; i < count; ++i) {
        if (values != nullptr && values[i] != nullptr) {
            result.emplace_back(values[i]);
        } else {
            result.emplace_back();
        }
    }
    return result;
}

int run_plugin_ex_impl(pham_session& session,
                       const std::string& name,
                       const std::string& output_dir,
                       const std::vector<std::string>& args,
                       const std::vector<std::string>& plugin_dirs,
                       bool capture_stdout,
                       char* stdout_buf,
                       size_t stdout_cap,
                       size_t* stdout_len)
{
    if (stdout_len != nullptr) {
        *stdout_len = 0;
    }
    if (!capture_stdout) {
        run_plugin_impl(session, name, output_dir, args, plugin_dirs);
        return 0;
    }
#if defined(_WIN32)
    // Stdout capture is implemented on POSIX; run normally elsewhere.
    run_plugin_impl(session, name, output_dir, args, plugin_dirs);
    return 0;
#else
    std::fflush(stdout);
    const int saved_fd = dup(fileno(stdout));
    std::FILE* tmp = std::tmpfile();
    if (saved_fd < 0 || tmp == nullptr) {
        if (saved_fd >= 0) {
            close(saved_fd);
        }
        if (tmp != nullptr) {
            std::fclose(tmp);
        }
        run_plugin_impl(session, name, output_dir, args, plugin_dirs);
        return 0;
    }
    dup2(fileno(tmp), fileno(stdout));
    std::string failure;
    bool ok = true;
    try {
        run_plugin_impl(session, name, output_dir, args, plugin_dirs);
    } catch (const phametron::Error& error) {
        ok = false;
        failure = error.what();
    } catch (const std::exception& error) {
        ok = false;
        failure = error.what();
    } catch (...) {
        ok = false;
        failure = "unknown error in phametron plugin run";
    }
    std::fflush(stdout);
    dup2(saved_fd, fileno(stdout));
    close(saved_fd);
    std::fseek(tmp, 0, SEEK_END);
    const long size = std::ftell(tmp);
    std::fseek(tmp, 0, SEEK_SET);
    const std::size_t total = size > 0 ? static_cast<std::size_t>(size) : 0U;
    if (stdout_len != nullptr) {
        *stdout_len = total;
    }
    if (stdout_buf != nullptr && stdout_cap > 0) {
        const std::size_t take = std::min<std::size_t>(total, stdout_cap - 1);
        if (take > 0) {
            const std::size_t read = std::fread(stdout_buf, 1, take, tmp);
            stdout_buf[read] = '\0';
        } else {
            stdout_buf[0] = '\0';
        }
    }
    std::fclose(tmp);
    if (!ok) {
        PHAMETRON_THROW(InvalidState, "{}", failure);
    }
    return 0;
#endif
}

std::unique_ptr<phametron::Ephemeris>
open_ephemeris_for_model(const phametron::TimingModel& model)
{
    try {
        const std::string ephem_name =
            model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
        const std::string path =
            (model.config().ephem_direct || ephem_name.find('/') != std::string::npos)
                ? ephem_name
                : phametron::resolve_ephemeris_path(ephem_name);
        return phametron::Ephemeris::open(path, model.config().units != "TDB");
    } catch (...) {
        return nullptr;
    }
}

void global_compute_residuals_impl(pham_global_session& session)
{
    if (session.pulsars.empty()) {
        PHAMETRON_THROW(InvalidState, "no pulsars added to the global session");
    }
    if (session.ephemeris == nullptr) {
        session.ephemeris = open_ephemeris_for_model(session.pulsars[0].model);
    }
    for (pham_global_session::PulsarEntry& entry : session.pulsars) {
        entry.caches = phametron::compute_residuals(entry.model,
                                                    entry.tim.toas,
                                                    session.ephemeris.get());
    }
    session.residuals_ready = true;
}

const pham_global_session::PulsarEntry& global_entry(const pham_global_session& session,
                                                     uint32_t index)
{
    if (index >= session.pulsars.size()) {
        PHAMETRON_THROW(InvalidArgument, "pulsar index out of range");
    }
    return session.pulsars[index];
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
        session->par_path = path;
        session->tim_path.clear();
        session->tim = phametron::TimFile{};
        session->caches.clear();
        session->ephemeris.reset();
        session->ephemeris_override.clear();
        session->par_loaded = true;
        session->tim_loaded = false;
        session->residuals_ready = false;
        session->prefit_ready = false;
        session->prefit_residual_seconds.clear();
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
        session->tim_path = path;
        session->tim = std::move(parsed);
        session->tim_loaded = true;
        session->residuals_ready = false;
        session->caches.clear();
        session->prefit_ready = false;
        session->prefit_residual_seconds.clear();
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
        capture_prefit(*session);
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
        session->prefit_ready = false;
        session->prefit_residual_seconds.clear();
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
        session->prefit_ready = false;
        session->prefit_residual_seconds.clear();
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
    session->prefit_ready = false;
    session->prefit_residual_seconds.clear();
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
    session->prefit_ready = false;
    session->prefit_residual_seconds.clear();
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
    session->prefit_ready = false;
    session->prefit_residual_seconds.clear();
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
            if (!session->prefit_ready) {
                capture_prefit(*session);
            }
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

int pham_session_fit_gls(pham_session* session,
                         const char* covariance_file,
                         int32_t rescale,
                         int32_t apply,
                         char* err,
                         size_t err_len)
{
    if (session == nullptr || covariance_file == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        // t2fit.C:168: the Cholesky/GLS path forces fitMode=1 (weighted) and
        // sorts the TOA sequence by SAT once before forming residuals.
        if (!session->par_loaded) {
            PHAMETRON_THROW(InvalidState,
                            "no parameter file loaded (call load_par first)");
        }
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        session->model.config().weighted_fit = true;
        std::vector<std::size_t> order(session->tim.toas.size());
        for (std::size_t i = 0; i < order.size(); ++i) {
            order[i] = i;
        }
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return session->tim.toas[a].site_arrival_time.days
                   < session->tim.toas[b].site_arrival_time.days;
        });
        std::vector<phametron::ToaInput> sorted_toas;
        sorted_toas.reserve(order.size());
        for (std::size_t index : order) {
            sorted_toas.push_back(std::move(session->tim.toas[index]));
        }
        session->tim.toas = std::move(sorted_toas);
        if (session->residuals_ready && session->caches.size() == order.size()) {
            std::vector<phametron::ToaCache> sorted_caches;
            sorted_caches.reserve(order.size());
            for (std::size_t index : order) {
                sorted_caches.push_back(std::move(session->caches[index]));
            }
            session->caches = std::move(sorted_caches);
        } else {
            session->residuals_ready = false;
            session->caches.clear();
        }
        session->design.reset();
        session->solution.reset();
        session->labels.clear();
        session->label_strings.clear();
        if (!session->residuals_ready) {
            run_residuals(*session);
        }
        build_design_impl(*session);
        const phametron::DesignMatrix& design = *session->design;
        std::vector<double> row_sats;
        std::vector<double> row_freqs;
        row_sats.reserve(design.observation_indices.size());
        row_freqs.reserve(design.observation_indices.size());
        for (std::size_t idx : design.observation_indices) {
            if (idx < session->tim.toas.size()) {
                const phametron::ToaInput& toa = session->tim.toas[idx];
                row_sats.push_back(static_cast<double>(toa.site_arrival_time.days));
                row_freqs.push_back(toa.observing_frequency_mhz);
            }
        }
        phametron::FitSolution solution =
            phametron::solve_least_squares_gls(design,
                                               covariance_file,
                                               rescale != 0,
                                               row_sats,
                                               row_freqs,
                                               session->model.config().pulsar_name);
        if (apply != 0) {
            if (!session->prefit_ready) {
                capture_prefit(*session);
            }
            phametron::apply_parameter_updates(session->model, design, solution);
            phametron::subtract_tn_poly(session->model,
                                        session->tim.toas,
                                        session->caches);
            session->solution = std::move(solution);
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


int pham_session_write_polyco(pham_session* session,
                              const char* spec_text,
                              const char* file_prefix,
                              char* err,
                              size_t err_len)
{
    if (session == nullptr || spec_text == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        std::istringstream stream(spec_text);
        std::string s1;
        std::string s2;
        std::string maxha;
        std::string site;
        std::string freq;
        int nspan = 0;
        int ncoeff = 0;
        if (!(stream >> s1 >> s2 >> nspan >> ncoeff >> maxha >> site >> freq)) {
            PHAMETRON_THROW(InvalidArgument,
                            "error parsing polyco arguments: \"{}\" (expected "
                            "\"MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ\")",
                            spec_text);
        }
        phametron::PolycoSpec spec;
        spec.mjd_start = std::strtold(s1.c_str(), nullptr);
        spec.mjd_end = std::strtold(s2.c_str(), nullptr);
        spec.nspan = nspan;
        spec.ncoeff = ncoeff;
        spec.maxha = std::strtold(maxha.c_str(), nullptr);
        spec.site = site;
        spec.freq = std::strtold(freq.c_str(), nullptr);
        spec.file_prefix = file_prefix != nullptr ? file_prefix : "";
        session->ephemeris = open_ephemeris_for_model(session->model);
        phametron::write_polyco(session->model, session->ephemeris.get(), spec);
    });
}

int pham_session_write_predictor(pham_session* session,
                                 const char* spec_text,
                                 char* err,
                                 size_t err_len)
{
    if (session == nullptr || spec_text == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        std::istringstream stream(spec_text);
        std::string site;
        std::string mjd1;
        std::string mjd2;
        std::string freq1;
        std::string freq2;
        std::string seg;
        int ntime = 0;
        int nfreq = 0;
        if (!(stream >> site >> mjd1 >> mjd2 >> freq1 >> freq2 >> ntime >> nfreq
              >> seg)) {
            PHAMETRON_THROW(InvalidArgument,
                            "error parsing predictor arguments: \"{}\" (expected "
                            "\"site mjd1 mjd2 freq1 freq2 ntimecoeff nfreqcoeff "
                            "seg_length(s)\")",
                            spec_text);
        }
        phametron::PredictorSpec spec;
        spec.site = site;
        spec.mjd_start = std::strtold(mjd1.c_str(), nullptr);
        spec.mjd_end = std::strtold(mjd2.c_str(), nullptr);
        spec.freq_start = std::strtold(freq1.c_str(), nullptr);
        spec.freq_end = std::strtold(freq2.c_str(), nullptr);
        spec.ntimecoeff = ntime % 2 ? ntime + 1 : ntime;
        spec.nfreqcoeff = nfreq % 2 ? nfreq + 1 : nfreq;
        spec.segment_length = std::strtold(seg.c_str(), nullptr) / 86400.0L;
        session->ephemeris = open_ephemeris_for_model(session->model);
        phametron::write_predictor(session->model, session->ephemeris.get(), spec);
    });
}

int pham_session_filter_flags(pham_session* session,
                              const char* const* tokens,
                              uint32_t n_tokens,
                              char* err,
                              size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        phametron::apply_filter_flags(session->tim.toas,
                                      c_string_vector(tokens, n_tokens));
        invalidate_toa_state(*session);
    });
}

int pham_session_pass_flags(pham_session* session,
                            const char* const* tokens,
                            uint32_t n_tokens,
                            char* err,
                            size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        phametron::apply_pass_flags(session->tim.toas, c_string_vector(tokens, n_tokens));
        invalidate_toa_state(*session);
    });
}

int pham_session_delete_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        phametron::apply_delete_file(session->tim.toas, path);
        invalidate_toa_state(*session);
    });
}

int pham_session_modify_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        phametron::apply_modify_file(session->tim.toas, path);
        invalidate_toa_state(*session);
    });
}

int pham_session_select_file(pham_session* session,
                             const char* path,
                             char* err,
                             size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        phametron::apply_select_file(session->tim.toas, path);
        invalidate_toa_state(*session);
    });
}

int pham_session_set_dm_file(pham_session* session,
                             const char* path,
                             int32_t trim_only,
                             char* err,
                             size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        std::ifstream in(path);
        if (!in) {
            PHAMETRON_THROW(FileNotFound, "cannot open DM file '{}'", path);
        }
        float start_dm_mjd = 0.0f;
        std::vector<float> dmvals;
        std::string line;
        while (std::getline(in, line)) {
            const std::size_t first = line.find_first_not_of(" \t\r");
            if (first == std::string::npos || line[first] == '#') {
                continue;
            }
            float tt = 0.0f;
            float dm = 0.0f;
            if (std::sscanf(line.c_str(), "%f %f", &tt, &dm) == 2) {
                if (dmvals.empty()) {
                    start_dm_mjd = tt;
                }
                dmvals.push_back(dm);
            }
        }
        for (phametron::ToaInput& toa : session->tim.toas) {
            const int idx = static_cast<int>(
                toa.site_arrival_time.days
                - static_cast<phametron::long_double>(start_dm_mjd) + 0.5L);
            if (idx > 0) {
                if (idx >= static_cast<int>(dmvals.size())) {
                    toa.is_deleted = true;
                } else if (trim_only == 0) {
                    char buffer[64];
                    std::snprintf(
                        buffer,
                        sizeof(buffer),
                        "%g",
                        static_cast<double>(dmvals[static_cast<std::size_t>(idx)]));
                    toa.flags.push_back({ "dm", buffer });
                }
            } else {
                toa.is_deleted = true;
            }
        }
        invalidate_toa_state(*session);
    });
}

int pham_session_simulate(pham_session* session,
                          double amplitude,
                          char* err,
                          size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        for (phametron::ToaInput& toa : session->tim.toas) {
            const phametron::long_double sat = toa.site_arrival_time.days;
            const phametron::long_double delta =
                (amplitude / 86400.0) * std::sin(0.003 * sat);
            toa.site_arrival_time = phametron::MJD(sat + delta);
        }
        invalidate_toa_state(*session);
    });
}

int pham_session_set_start_last(pham_session* session,
                                double days,
                                char* err,
                                size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->tim_loaded || session->tim.toas.empty()) {
            PHAMETRON_THROW(InvalidState, "no TOAs loaded");
        }
        if (!(days > 0.0)) {
            PHAMETRON_THROW(InvalidArgument, "days must be positive");
        }
        phametron::ParameterValue start;
        start.name = "START";
        start.value = session->tim.toas.back().site_arrival_time.days
                      - static_cast<phametron::long_double>(days);
        start.is_set = true;
        start.fit_flag = 1;
        start.is_fitted = true;
        session->model.set_parameter(std::move(start));
        invalidate_toa_state(*session);
    });
}

int pham_session_set_epoch(pham_session* session,
                           const char* spec,
                           char* err,
                           size_t err_len)
{
    if (session == nullptr || spec == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (!session->par_loaded) {
            PHAMETRON_THROW(InvalidState,
                            "no parameter file loaded (call load_par first)");
        }
        if (!session->tim_loaded) {
            PHAMETRON_THROW(InvalidState, "no TOA file loaded (call load_tim first)");
        }
        const phametron::MJD new_epoch =
            phametron::resolve_epoch_specification(session->model,
                                                   session->tim.toas,
                                                   spec);
        phametron::update_epoch(session->model, new_epoch);
        invalidate_toa_state(*session);
    });
}

void pham_session_clear_jumps(pham_session* session)
{
    if (session == nullptr) {
        return;
    }
    session->model.clear_jumps();
    invalidate_toa_state(*session);
}

int pham_session_run_plugin(pham_session* session,
                            const char* plugin_name,
                            const char* output_dir,
                            const char* const* args,
                            uint32_t n_args,
                            char* err,
                            size_t err_len)
{
    if (session == nullptr || plugin_name == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        run_plugin_impl(*session,
                        plugin_name,
                        output_dir != nullptr ? output_dir : ".",
                        c_string_vector(args, n_args),
                        {});
    });
}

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
                               size_t err_len)
{
    if (session == nullptr || plugin_name == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        run_plugin_ex_impl(*session,
                           plugin_name,
                           output_dir != nullptr ? output_dir : ".",
                           c_string_vector(args, n_args),
                           c_string_vector(plugin_dirs, n_dirs),
                           capture_stdout != 0,
                           stdout_buf,
                           stdout_cap,
                           stdout_len);
    });
}

const char* pham_list_plugins_json(const char* const* plugin_dirs,
                                   uint32_t n_dirs,
                                   char* err,
                                   size_t err_len)
{
    try {
        thread_local std::string result;
        result = list_plugins_json_impl(c_string_vector(plugin_dirs, n_dirs));
        return result.c_str();
    } catch (const phametron::Error& error) {
        write_error(err, err_len, error.what());
        return nullptr;
    } catch (const std::exception& error) {
        write_error(err, err_len, error.what());
        return nullptr;
    } catch (...) {
        write_error(err, err_len, "unknown error in plugin listing");
        return nullptr;
    }
}


pham_global_session* pham_global_session_new(void)
{
    return new (std::nothrow) pham_global_session();
}

void pham_global_session_free(pham_global_session* session) { delete session; }

int pham_global_session_add_pulsar(pham_global_session* session,
                                   const char* par_path,
                                   const char* tim_path,
                                   char* err,
                                   size_t err_len)
{
    if (session == nullptr || par_path == nullptr || tim_path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        pham_global_session::PulsarEntry entry;
        entry.par_path = par_path;
        entry.tim_path = tim_path;
        entry.model = phametron::read_par_file(par_path);
        entry.tim = phametron::read_tim_file(tim_path);
        phametron::merge_tim_phase_jumps(entry.model, entry.tim.header);
        phametron::merge_tim_noise(entry.model, entry.tim.header.noise);
        if (entry.tim.header.mode_set) {
            entry.model.config().weighted_fit = entry.tim.header.mode != 0;
        }
        phametron::apply_par_toa_offsets(entry.model, entry.tim.toas);
        phametron::apply_noise_inflation(entry.model, entry.tim.toas);
        phametron::apply_toa_flag_time_offsets(entry.tim.toas);
        phametron::generate_fjump(entry.model, entry.tim.toas);
        entry.model.config().global_fit = true;
        session->pulsars.push_back(std::move(entry));
        session->residuals_ready = false;
        session->solution.reset();
        session->ephemeris.reset();
        session->fit_labels.clear();
        session->fit_global_flags.clear();
    });
}

int pham_global_session_load_global_par(pham_global_session* session,
                                        const char* path,
                                        char* err,
                                        size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (session->pulsars.empty()) {
            PHAMETRON_THROW(InvalidState,
                            "add at least one pulsar before the global par");
        }
        const auto lines = phametron::tokenize_par_file(path);
        for (pham_global_session::PulsarEntry& entry : session->pulsars) {
            for (const auto& [raw_line, parsed] : lines) {
                phametron::apply_par_line_to_model(entry.model,
                                                   raw_line,
                                                   parsed,
                                                   path,
                                                   parsed.line_number,
                                                   false);
            }
            phametron::resolve_parameter_links(entry.model);
        }
        for (std::size_t i = 0; i < session->pulsars.size(); ++i) {
            session->pulsars[i].model.config().global_first_model = (i == 0);
        }
        session->global_par_path = path;
        session->residuals_ready = false;
        session->solution.reset();
        session->ephemeris.reset();
        session->fit_labels.clear();
        session->fit_global_flags.clear();
    });
}

int pham_global_session_compute_residuals(pham_global_session* session,
                                          char* err,
                                          size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        session->solution.reset();
        session->fit_labels.clear();
        session->fit_global_flags.clear();
        global_compute_residuals_impl(*session);
    });
}

int pham_global_session_fit(pham_global_session* session,
                            int32_t rescale,
                            char* err,
                            size_t err_len)
{
    if (session == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    return guarded(err, err_len, [&] {
        if (session->pulsars.empty()) {
            PHAMETRON_THROW(InvalidState, "no pulsars added to the global session");
        }
        if (!session->residuals_ready) {
            global_compute_residuals_impl(*session);
        }
        std::vector<phametron::DesignMatrix> designs;
        designs.reserve(session->pulsars.size());
        for (pham_global_session::PulsarEntry& entry : session->pulsars) {
            entry.design =
                phametron::build_design_matrix(entry.model, entry.tim.toas, entry.caches);
            designs.push_back(*entry.design);
        }
        std::vector<std::string> names;
        names.reserve(session->pulsars.size());
        for (const pham_global_session::PulsarEntry& entry : session->pulsars) {
            names.push_back(entry.model.config().pulsar_name);
        }
        const phametron::GlobalFitSolution global =
            phametron::solve_global_fit(designs,
                                        rescale != 0,
                                        session->pulsars[0].model.config().robust,
                                        names);
        for (std::size_t m = 0; m < session->pulsars.size(); ++m) {
            pham_global_session::PulsarEntry& entry = session->pulsars[m];
            phametron::FitSolution mapped;
            const auto& map = global.model_column_map[m];
            mapped.updates.resize(map.size());
            mapped.uncertainties.resize(map.size());
            for (std::size_t k = 0; k < map.size(); ++k) {
                mapped.updates[k] = global.solution.updates[map[k]];
                mapped.uncertainties[k] = global.solution.uncertainties[map[k]];
            }
            mapped.chi_squared = global.solution.chi_squared;
            mapped.ndata = global.solution.ndata;
            mapped.nparams = global.solution.nparams;
            phametron::apply_parameter_updates(entry.model, designs[m], mapped, false);
            phametron::subtract_tn_poly(entry.model, entry.tim.toas, entry.caches, false);
        }
        session->solution = global;
        session->fit_labels.clear();
        session->fit_global_flags.clear();
        for (const phametron::GlobalFitColumn& column : global.columns) {
            const phametron::TimingModel* label_model = &session->pulsars[0].model;
            if (!column.is_global) {
                for (const pham_global_session::PulsarEntry& entry : session->pulsars) {
                    if (entry.model.config().pulsar_name == column.pulsar_name) {
                        label_model = &entry.model;
                        break;
                    }
                }
            }
            session->fit_labels.push_back(
                phametron::reference_display_label(*label_model,
                                                   column.label,
                                                   column.counter));
            session->fit_global_flags.push_back(column.is_global ? 1 : 0);
        }
        global_compute_residuals_impl(*session);
    });
}

uint32_t pham_global_session_num_pulsars(const pham_global_session* session)
{
    return session != nullptr ? static_cast<uint32_t>(session->pulsars.size()) : 0U;
}

const char* pham_global_session_pulsar_name(const pham_global_session* session,
                                            uint32_t index)
{
    if (session == nullptr || index >= session->pulsars.size()) {
        return nullptr;
    }
    return session->pulsars[index].model.config().pulsar_name.c_str();
}

uint32_t pham_global_session_fit_nparams(const pham_global_session* session)
{
    return session != nullptr && session->solution.has_value()
               ? static_cast<uint32_t>(session->fit_labels.size())
               : 0U;
}

const char* pham_global_session_fit_label(const pham_global_session* session,
                                          uint32_t index)
{
    if (session == nullptr || index >= session->fit_labels.size()) {
        return nullptr;
    }
    return session->fit_labels[index].c_str();
}

int32_t pham_global_session_fit_is_global(const pham_global_session* session,
                                          uint32_t index)
{
    if (session == nullptr || index >= session->fit_global_flags.size()) {
        return 0;
    }
    return session->fit_global_flags[index];
}

double pham_global_session_fit_update(const pham_global_session* session, uint32_t index)
{
    if (session == nullptr || !session->solution.has_value()
        || index >= session->solution->solution.updates.size()) {
        return 0.0;
    }
    return session->solution->solution.updates[index];
}

double pham_global_session_fit_uncertainty(const pham_global_session* session,
                                           uint32_t index)
{
    if (session == nullptr || !session->solution.has_value()
        || index >= session->solution->solution.uncertainties.size()) {
        return 0.0;
    }
    return session->solution->solution.uncertainties[index];
}

double pham_global_session_fit_chi_squared(const pham_global_session* session)
{
    return session != nullptr && session->solution.has_value()
               ? session->solution->solution.chi_squared
               : 0.0;
}

int pham_global_session_get_covariance(const pham_global_session* session,
                                       double* values,
                                       uint32_t capacity,
                                       char* err,
                                       size_t err_len)
{
    if (session == nullptr || !session->solution.has_value()
        || session->solution->solution.covariance.empty()) {
        write_error(err, err_len, "global fit solution has no covariance matrix");
        return 1;
    }
    const std::vector<double>& source = session->solution->solution.covariance;
    if (capacity < source.size() || values == nullptr) {
        write_error(err, err_len, "output buffer too small");
        return 1;
    }
    std::copy(source.begin(), source.end(), values);
    return 0;
}

uint32_t pham_global_session_num_parameters(const pham_global_session* session,
                                            uint32_t pulsar_index)
{
    if (session == nullptr || pulsar_index >= session->pulsars.size()) {
        return 0U;
    }
    return static_cast<uint32_t>(
        session->pulsars[pulsar_index].model.parameters().size());
}

const char* pham_global_session_parameter_name(const pham_global_session* session,
                                               uint32_t pulsar_index,
                                               uint32_t parameter_index)
{
    if (session == nullptr || pulsar_index >= session->pulsars.size()
        || parameter_index >= session->pulsars[pulsar_index].model.parameters().size()) {
        return nullptr;
    }
    auto it = session->pulsars[pulsar_index].model.parameters().begin();
    std::advance(it, parameter_index);
    return it->first.c_str();
}

const char* pham_global_session_toa_site(const pham_global_session* session,
                                         uint32_t pulsar_index,
                                         uint32_t toa_index)
{
    if (session == nullptr || pulsar_index >= session->pulsars.size()
        || toa_index >= session->pulsars[pulsar_index].tim.toas.size()) {
        return nullptr;
    }
    return session->pulsars[pulsar_index].tim.toas[toa_index].observatory_id.c_str();
}

int pham_global_session_get_parameter(const pham_global_session* session,
                                      uint32_t pulsar_index,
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
    try {
        const pham_global_session::PulsarEntry& entry =
            global_entry(*session, pulsar_index);
        const phametron::ParameterValue* parameter = entry.model.find_parameter(name);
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
    } catch (const phametron::Error& error) {
        write_error(err, err_len, error.what());
        return 1;
    }
}

int pham_global_session_write_par(const pham_global_session* session,
                                  uint32_t pulsar_index,
                                  const char* path,
                                  char* err,
                                  size_t err_len)
{
    if (session == nullptr || path == nullptr) {
        write_error(err, err_len, "invalid argument");
        return 1;
    }
    try {
        const pham_global_session::PulsarEntry& entry =
            global_entry(*session, pulsar_index);
        phametron::write_par_file(entry.model,
                                  path,
                                  fitted_uncertainties(entry.model),
                                  &entry.tim.toas);
        return 0;
    } catch (const phametron::Error& error) {
        write_error(err, err_len, error.what());
        return 1;
    }
}

uint32_t pham_global_session_num_toas(const pham_global_session* session,
                                      uint32_t pulsar_index)
{
    if (session == nullptr || pulsar_index >= session->pulsars.size()) {
        return 0U;
    }
    return static_cast<uint32_t>(session->pulsars[pulsar_index].tim.toas.size());
}

int pham_global_session_get_results(pham_global_session* session,
                                    uint32_t pulsar_index,
                                    double* sat_mjd,
                                    double* bat_mjd,
                                    double* residual_seconds,
                                    double* error_seconds,
                                    double* freq_mhz,
                                    int32_t* deleted,
                                    char* err,
                                    size_t err_len)
{
    if (session == nullptr || pulsar_index >= session->pulsars.size()
        || !session->residuals_ready) {
        write_error(err, err_len, "residuals are not computed");
        return 1;
    }
    const pham_global_session::PulsarEntry& entry = session->pulsars[pulsar_index];
    if (entry.caches.size() != entry.tim.toas.size()) {
        write_error(err, err_len, "residuals are not computed");
        return 1;
    }
    for (std::size_t i = 0; i < entry.tim.toas.size(); ++i) {
        const phametron::ToaInput& toa = entry.tim.toas[i];
        const phametron::ToaCache& cache = entry.caches[i];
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

} // extern "C"
