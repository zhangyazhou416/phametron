// TEMPO2 averageData plugin engine — see include/phametron/fit/average_data.hpp
// and plugin/averageData_plug.C for the reference implementation.

#include "phametron/fit/average_data.hpp"

#include "internal/log_macros.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/model/update_epoch.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace phametron {

namespace {

std::string join_path(const std::string& dir, const std::string& name)
{
    if (!name.empty() && name[0] == '/') {
        return name;
    }
    std::string result = dir.empty() ? std::string(".") : dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += name;
    return result;
}

std::string normalized_flag_name(std::string name)
{
    if (!name.empty() && name[0] == '-') {
        name.erase(0, 1);
    }
    return name;
}

void write_short_tim(const std::string& path, const std::vector<ToaInput>& selected)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(FileNotFound, "averageData: cannot write short.tim '{}'", path);
    }
    std::fprintf(out, "FORMAT 1\n");
    for (const ToaInput& toa : selected) {
        std::fprintf(out,
                     "%s %.8f %.17Lf %.5f %s ",
                     toa.source_archive.c_str(),
                     toa.observing_frequency_mhz,
                     toa.site_arrival_time.days,
                     toa.toa_uncertainty_us,
                     toa.observatory_id.c_str());
        for (const ToaFlag& flag : toa.flags) {
            std::string name = flag.name;
            if (name.empty() || name[0] != '-') {
                name = "-" + name;
            }
            std::fprintf(out, " %s %s ", name.c_str(), flag.value.c_str());
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

std::unique_ptr<Ephemeris> open_engine_ephemeris(const TimingModel& model)
{
    try {
        const std::string ephem_name =
            model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
        const std::string path =
            (model.config().ephem_direct || ephem_name.find('/') != std::string::npos)
                ? ephem_name
                : resolve_ephemeris_path(ephem_name);
        return Ephemeris::open(path, model.config().units != "TDB");
    } catch (...) {
        return nullptr;
    }
}

struct FitOutcome {
    long double offset = 0.0L;
    long double offset_error = 0.0L;
    FitSolution solution;
    DesignMatrix design;
};

FitOutcome fit_stride(TimingModel& model,
                      const std::vector<ToaInput>& toas,
                      const std::vector<ToaCache>& caches,
                      bool fit_f0)
{
    model.clear_fit_flags();
    if (fit_f0) {
        ParameterValue* f0 = model.find_parameter("F0");
        if (f0 != nullptr) {
            f0->is_set = true;
            f0->is_fitted = true;
            f0->fit_flag = 1;
        }
    }
    DesignMatrix design = build_design_matrix(model, toas, caches);
    // t2Fit rescales errors by the reduced chi2 (fitMode 0 always); the
    // design column 0 is the DC offset and is left unapplied to residuals.
    FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
    // t2Fit applies the fitted parameters (F0 with -fitf0; the offset only
    // updates psr.offset, which apply_parameter_updates mirrors by ignoring
    // the ZERO column for residuals).
    apply_parameter_updates(model, design, solution, false);
    FitOutcome outcome;
    outcome.design = std::move(design);
    outcome.solution = std::move(solution);
    for (std::size_t c = 0; c < outcome.design.columns.size(); ++c) {
        if (outcome.design.columns[c].parameter_name == "ZERO") {
            if (c < outcome.solution.updates.size()) {
                outcome.offset = outcome.solution.updates[c];
            }
            if (c < outcome.solution.uncertainties.size()) {
                outcome.offset_error = outcome.solution.uncertainties[c];
            }
            break;
        }
    }
    return outcome;
}

} // namespace

AverageDataStrideResult run_average_data_stride(const AverageDataStrideRequest& request)
{
    if (request.par_path.empty() || request.tim_path.empty()) {
        PHAMETRON_THROW(InvalidArgument,
                        "averageData: stride par/tim paths are required");
    }
    // Reference reads the full tim via readTimfile (raw SAT, directives only)
    // before selecting the stride window.
    TimFile full_tim = read_tim_file(request.tim_path);
    std::vector<ToaInput> selected;
    for (const ToaInput& toa : full_tim.toas) {
        const long double sat = toa.site_arrival_time.days;
        if (static_cast<double>(sat) >= request.mjd1
            && static_cast<double>(sat) < request.mjd2) {
            selected.push_back(toa);
        }
    }
    if (selected.empty()) {
        PHAMETRON_THROW(InvalidState,
                        "averageData: Cannot identify any points within the current "
                        "region: mjd = {:.15f} to {:.15f}",
                        request.mjd1,
                        request.mjd2);
    }
    long double av_mjd = 0.0L;
    for (const ToaInput& toa : selected) {
        av_mjd += toa.site_arrival_time.days;
    }
    av_mjd /= static_cast<long double>(selected.size());
    const long double centre_mjd = av_mjd;

    const std::string output_dir =
        request.output_dir.empty() ? std::string(".") : request.output_dir;
    const std::string short_path = join_path(output_dir, "short.tim");
    write_short_tim(short_path, selected);

    // Read the par and the freshly written short.tim, then run the same
    // pre-process subset as preProcess(psr,1,argc,argv) with -epoch centre.
    TimingModel model = read_par_file(request.par_path);
    TimFile tim = read_tim_file(short_path);
    apply_par_toa_offsets(model, tim.toas);
    apply_noise_inflation(model, tim.toas);
    apply_toa_flag_time_offsets(tim.toas);
    generate_fjump(model, tim.toas);
    char epoch_text[64];
    std::snprintf(epoch_text,
                  sizeof(epoch_text),
                  "%.5f",
                  static_cast<double>(centre_mjd));
    const long double epoch_value = std::strtold(epoch_text, nullptr);
    update_epoch(model, MJD(epoch_value));

    // Reference turns off all fitting, then optionally fits F0; START/FINISH
    // are set to the stride window as SAT bounds (fit flag 1).
    model.clear_fit_flags();
    {
        ParameterValue start;
        start.name = "START";
        start.value = static_cast<long double>(request.mjd1);
        start.is_set = true;
        start.fit_flag = 1;
        start.is_fitted = true;
        model.set_parameter(std::move(start));
        ParameterValue finish;
        finish.name = "FINISH";
        finish.value = static_cast<long double>(request.mjd2);
        finish.is_set = true;
        finish.fit_flag = 1;
        finish.is_fitted = true;
        model.set_parameter(std::move(finish));
    }

    std::unique_ptr<Ephemeris> ephemeris = open_engine_ephemeris(model);
    std::vector<ToaCache> caches = compute_residuals(model, tim.toas, ephemeris.get());

    // strideN.res: prefit residuals relative to centreMJD.
    const std::string stride_res_path =
        join_path(output_dir, "stride" + std::to_string(request.stride_index) + ".res");
    if (std::FILE* res = std::fopen(stride_res_path.c_str(), "w")) {
        for (std::size_t k = 0; k < tim.toas.size(); ++k) {
            std::fprintf(
                res,
                "%g %g %g\n",
                static_cast<double>(tim.toas[k].site_arrival_time.days - centre_mjd),
                static_cast<double>(caches[k].residual.value),
                static_cast<double>(tim.toas[k].toa_uncertainty_us * 1.0e-6));
        }
        std::fclose(res);
    }

    // Reference does two formBats/formResiduals/t2Fit passes (the second after
    // the first fit's updates). For the offset-only fit the residuals don't
    // change; with -fitf0 the second pass uses the updated F0.
    FitOutcome outcome = fit_stride(model, tim.toas, caches, request.fit_f0);
    caches = compute_residuals(model, tim.toas, ephemeris.get());
    outcome = fit_stride(model, tim.toas, caches, request.fit_f0);
    caches = compute_residuals(model, tim.toas, ephemeris.get());

    // Closest selected TOA to centreMJD — replicate the reference's use of
    // obsn[stride_index] when resetting the distance (see averageData_plug.C).
    std::size_t closest = 0;
    double best_distance =
        std::fabs(static_cast<double>(tim.toas[0].site_arrival_time.days - centre_mjd));
    for (std::size_t k = 1; k < tim.toas.size(); ++k) {
        const double dist = std::fabs(
            static_cast<double>(tim.toas[k].site_arrival_time.days - centre_mjd));
        if (dist < best_distance) {
            best_distance = dist;
            closest = k;
            if (static_cast<std::size_t>(request.stride_index) < tim.toas.size()) {
                best_distance = std::fabs(static_cast<double>(
                    tim.toas[static_cast<std::size_t>(request.stride_index)]
                        .site_arrival_time.days
                    - centre_mjd));
            }
        }
    }
    const std::size_t nav = tim.toas.size();

    // Add the pseudo TOA and iterate its SAT by -(residual-offset)/86400.
    ToaInput pseudo;
    pseudo.source_archive = "avpt";
    pseudo.observing_frequency_mhz = tim.toas[closest].observing_frequency_mhz;
    pseudo.observatory_id = tim.toas[closest].observatory_id;
    pseudo.toa_uncertainty_us = static_cast<double>(outcome.offset_error) * 1.0e6;
    pseudo.site_arrival_time = MJD(centre_mjd);
    tim.toas.push_back(pseudo);
    const std::size_t pseudo_index = tim.toas.size() - 1;
    for (int iteration = 0; iteration < 3; ++iteration) {
        caches = compute_residuals(model, tim.toas, ephemeris.get());
        const long double residual = caches[pseudo_index].residual.value;
        tim.toas[pseudo_index].site_arrival_time =
            MJD(tim.toas[pseudo_index].site_arrival_time.days
                - (residual - outcome.offset) / 86400.0L);
    }
    caches = compute_residuals(model, tim.toas, ephemeris.get());

    const std::string stride_path =
        join_path(output_dir, "stride" + std::to_string(request.stride_index));
    if (std::FILE* diag = std::fopen(stride_path.c_str(), "w")) {
        for (std::size_t k = 0; k < tim.toas.size(); ++k) {
            std::fprintf(
                diag,
                "res3: %g %g %g\n",
                static_cast<double>(tim.toas[k].site_arrival_time.days - centre_mjd),
                static_cast<double>(caches[k].residual.value),
                static_cast<double>(tim.toas[k].toa_uncertainty_us * 1.0e-6));
        }
        std::fclose(diag);
    }

    AverageDataStrideResult result;
    result.sat_mjd = tim.toas[pseudo_index].site_arrival_time.days;
    result.freq_mhz = tim.toas[closest].observing_frequency_mhz;
    result.site = tim.toas[closest].observatory_id;
    if (nav == 1) {
        result.nfit = 1;
        result.error_us = tim.toas[0].toa_uncertainty_us;
    } else {
        result.nfit = static_cast<uint32_t>(nav + 1);
        result.error_us = static_cast<double>(outcome.offset_error) * 1.0e6;
    }
    result.flag_values.reserve(request.add_flags.size());
    // Flags are copied from the first selected TOA of short.tim (reference
    // inspects psr[0].obsn[0] right after adding the pseudo point).
    const std::vector<ToaFlag>& first_flags = tim.toas[0].flags;
    for (const std::string& requested : request.add_flags) {
        const std::string wanted = normalized_flag_name(requested);
        std::string value = "unknown";
        for (const ToaFlag& flag : first_flags) {
            if (normalized_flag_name(flag.name) == wanted) {
                value = flag.value;
            }
        }
        result.flag_values.push_back(value);
    }
    return result;
}

} // namespace phametron
