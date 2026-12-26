// TEMPO2 stridefit2 plugin engine — see plugin/stridefit2_plug.C.

#include "phametron/fit/stridefit.hpp"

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

std::string upper_ascii(std::string text)
{
    for (char& c : text) {
        if (c >= 'a' && c <= 'z') {
            c = static_cast<char>(c - 'a' + 'A');
        }
    }
    return text;
}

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

std::unique_ptr<Ephemeris> open_ephemeris_for_model(const TimingModel& model)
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

ParameterValue* find_param_ci(TimingModel& model, const std::string& label)
{
    ParameterValue* parameter = model.find_parameter(upper_ascii(label));
    if (parameter == nullptr) {
        parameter = model.find_parameter(label);
    }
    return parameter;
}

void set_bounds(TimingModel& model, double start, double end)
{
    ParameterValue s;
    s.name = "START";
    s.value = static_cast<long double>(start);
    s.is_set = true;
    s.fit_flag = 1;
    s.is_fitted = true;
    model.set_parameter(std::move(s));
    ParameterValue f;
    f.name = "FINISH";
    f.value = static_cast<long double>(end);
    f.is_set = true;
    f.fit_flag = 1;
    f.is_fitted = true;
    model.set_parameter(std::move(f));
}

void reset_to_prefit(TimingModel& model)
{
    for (const auto& [name, parameter] : model.parameters()) {
        (void)parameter;
        ParameterValue* mutable_parameter = model.find_parameter(name);
        if (mutable_parameter != nullptr) {
            mutable_parameter->value = mutable_parameter->prefit_value;
        }
    }
}

} // namespace

void run_stridefit(const StrideFitRequest& request)
{
    if (request.par_path.empty() || request.tim_path.empty()) {
        PHAMETRON_THROW(InvalidArgument, "stridefit2: par and tim paths are required");
    }
    if (!(request.dt > 0.0) || !(request.width > 0.0)) {
        PHAMETRON_THROW(InvalidArgument, "stridefit2: -dt and -width must be positive");
    }
    TimingModel model = read_par_file(request.par_path);
    TimFile tim = read_tim_file(request.tim_path);
    merge_tim_phase_jumps(model, tim.header);
    merge_tim_noise(model, tim.header.noise);
    if (tim.header.mode_set) {
        model.config().weighted_fit = tim.header.mode != 0;
    }
    apply_par_toa_offsets(model, tim.toas);
    apply_noise_inflation(model, tim.toas);
    apply_toa_flag_time_offsets(tim.toas);
    generate_fjump(model, tim.toas);

    std::vector<ParameterValue*> selected_params;
    selected_params.reserve(request.params.size());
    for (const std::string& label : request.params) {
        ParameterValue* parameter = find_param_ci(model, label);
        if (parameter == nullptr) {
            PHAMETRON_THROW(InvalidArgument,
                            "stridefit2: Cannot find parameter '{}'",
                            label);
        }
        parameter->is_set = true;
        selected_params.push_back(parameter);
    }
    const std::size_t nparam = selected_params.size();
    if (nparam == 0) {
        PHAMETRON_THROW(InvalidArgument, "stridefit2: at least one -param is required");
    }
    std::vector<std::string> param_labels;
    param_labels.reserve(nparam);
    for (std::size_t i = 0; i < nparam; ++i) {
        param_labels.push_back(upper_ascii(request.params[i]));
    }

    std::unique_ptr<Ephemeris> ephemeris = open_ephemeris_for_model(model);
    set_bounds(model, request.start, request.end);

    // Initial full-span fit (reference t2Fit before the sliding loop).
    {
        std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution =
            solve_least_squares(design,
                                !model.config().weighted_fit || true,
                                SolverKind::Qr);
        apply_parameter_updates(model, design, solution, false);
        subtract_tn_poly(model, tim.toas, caches, false);
    }
    std::vector<long double> original_values(nparam, 0.0L);
    for (std::size_t i = 0; i < nparam; ++i) {
        original_values[i] = selected_params[i]->value;
    }

    std::vector<double> values;
    std::vector<double> errors;
    std::vector<double> starts;
    std::vector<double> ends;
    std::vector<double> times;
    values.reserve(256);
    errors.reserve(256);
    starts.reserve(256);
    ends.reserve(256);
    times.reserve(256);

    const std::string output_dir =
        request.output_dir.empty() ? std::string(".") : request.output_dir;
    double t = request.start + request.width / 2.0;
    while (t < request.end) {
        model.clear_fit_flags();
        for (ParameterValue* parameter : selected_params) {
            parameter->is_fitted = true;
            parameter->fit_flag = 1;
        }
        set_bounds(model, t - request.width / 2.0, t + request.width / 2.0);
        update_epoch(model, MJD(static_cast<long double>(t)));
        if (request.delta_correct_epoch) {
            for (std::size_t i = 0; i < nparam; ++i) {
                original_values[i] = selected_params[i]->value;
            }
        }
        std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        int ndata = 0;
        for (const ToaInput& toa : tim.toas) {
            const long double sat = toa.site_arrival_time.days;
            if (sat > static_cast<long double>(t - request.width / 2.0)
                && sat < static_cast<long double>(t + request.width / 2.0)) {
                ++ndata;
            }
        }
        if (ndata < static_cast<int>(nparam + 2)) {
            t += request.dt;
            continue;
        }
        starts.push_back(t - request.width / 2.0);
        ends.push_back(t + request.width / 2.0);
        times.push_back(t);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution =
            solve_least_squares(design,
                                !model.config().weighted_fit || true,
                                SolverKind::Qr);
        apply_parameter_updates(model, design, solution, false);
        caches = compute_residuals(model, tim.toas, ephemeris.get());
        if (request.write_pars) {
            char name[64];
            std::snprintf(name, sizeof(name), "stride.%lf", t);
            write_par_file(model, join_path(output_dir, name), {}, &tim.toas);
        }
        for (std::size_t i = 0; i < nparam; ++i) {
            double value = static_cast<double>(selected_params[i]->value);
            if (request.delta) {
                value -= static_cast<double>(original_values[i]);
            }
            values.push_back(value);
            errors.push_back(static_cast<double>(selected_params[i]->uncertainty));
        }
        reset_to_prefit(model);
        t += request.dt;
    }

    const std::string path = join_path(output_dir, "stridefit.out");
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(FileNotFound, "stridefit2: cannot write '{}'", path);
    }
    std::fprintf(out, "#MJD    \t");
    for (const std::string& label : param_labels) {
        std::fprintf(out, "%s\t(err)\t", label.c_str());
    }
    std::fprintf(out, "\n");
    for (std::size_t iepoch = 0; iepoch < times.size(); ++iepoch) {
        std::fprintf(out, "%.1f", times[iepoch]);
        for (std::size_t i = 0; i < nparam; ++i) {
            std::fprintf(out,
                         "\t%.20g\t%g",
                         values[iepoch * nparam + i],
                         errors[iepoch * nparam + i]);
        }
        std::fprintf(out, "\t%.20g\t%g", starts[iepoch], ends[iepoch]);
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

} // namespace phametron
