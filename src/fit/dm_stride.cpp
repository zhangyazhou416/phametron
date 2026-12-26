// TEMPO2 dm plugin engine — see plugin/dm_plug.C and fit/dm.hpp.

#include "phametron/fit/dm.hpp"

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

#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace phametron {

namespace {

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

void set_bound(TimingModel& model, const char* name, double value)
{
    ParameterValue bound;
    bound.name = name;
    bound.value = static_cast<long double>(value);
    bound.is_set = true;
    bound.fit_flag = 1;
    bound.is_fitted = true;
    model.set_parameter(std::move(bound));
}

} // namespace

DmStrideResult run_dm_stride(const DmStrideRequest& request)
{
    if (request.par_path.empty() || request.tim_path.empty()) {
        PHAMETRON_THROW(InvalidArgument, "dm: par and tim paths are required");
    }
    if (!(request.mjd2 > request.mjd1)) {
        PHAMETRON_THROW(InvalidArgument,
                        "dm: FINISH {} <= START {}",
                        request.mjd2,
                        request.mjd1);
    }
    TimingModel model = read_par_file(request.par_path);
    TimFile tim = read_tim_file(request.tim_path);
    // Upstream quirk (dm_plug.C): the plugin never resets psr[0].nobs before
    // re-reading the tim file each stride, so TOAs accumulate across strides.
    // Replicate that by keeping stride_index + 2 identical copies (the initial
    // plugin read plus each loop re-read) for the stride fit.
    if (!tim.toas.empty()) {
        const std::vector<ToaInput> original = tim.toas;
        for (unsigned int copy = 0; copy <= request.stride_index; ++copy) {
            tim.toas.insert(tim.toas.end(), original.begin(), original.end());
        }
    }
    merge_tim_phase_jumps(model, tim.header);
    merge_tim_noise(model, tim.header.noise);
    if (tim.header.mode_set) {
        model.config().weighted_fit = tim.header.mode != 0;
    }
    apply_par_toa_offsets(model, tim.toas);
    apply_noise_inflation(model, tim.toas);
    apply_toa_flag_time_offsets(tim.toas);
    generate_fjump(model, tim.toas);

    const double centre_mjd = 0.5 * (request.mjd1 + request.mjd2);
    char epoch_text[64];
    std::snprintf(epoch_text, sizeof(epoch_text), "%.5f", centre_mjd);
    update_epoch(model, MJD(std::strtold(epoch_text, nullptr)));

    model.clear_fit_flags();
    set_bound(model, "START", request.mjd1);
    set_bound(model, "FINISH", request.mjd2);
    ParameterValue* dm = model.find_parameter("DM");
    if (dm == nullptr) {
        ParameterValue created;
        created.name = "DM";
        created.value = 0.0L;
        created.prefit_value = 0.0L;
        created.is_set = true;
        created.is_fitted = true;
        created.fit_flag = 1;
        model.set_parameter(std::move(created));
        dm = model.find_parameter("DM");
    }
    if (dm != nullptr) {
        dm->is_set = true;
        dm->is_fitted = true;
        dm->fit_flag = 1;
    }
    if (request.fit_f0) {
        ParameterValue* f0 = model.find_parameter("F0");
        if (f0 != nullptr) {
            f0->is_set = true;
            f0->is_fitted = true;
            f0->fit_flag = 1;
        }
    }

    std::unique_ptr<Ephemeris> ephemeris = open_ephemeris_for_model(model);
    std::vector<ToaCache> caches = compute_residuals(model, tim.toas, ephemeris.get());
    const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
    const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
    apply_parameter_updates(model, design, solution, false);


    DmStrideResult result;
    result.epoch_mjd = centre_mjd;
    result.nfit = static_cast<unsigned int>(design.data_row_count());
    if (dm != nullptr) {
        result.dm = static_cast<double>(dm->value);
        result.dm_error = static_cast<double>(dm->uncertainty);
    }
    return result;
}

} // namespace phametron
