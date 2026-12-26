// autoDM grid generation — see include/phametron/fit/auto_dm.hpp.

#include "phametron/fit/auto_dm.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/timing_model.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace phametron {

namespace {

constexpr double kDmConst = 2.41e-4;
constexpr double kStartFinishDelta = 1.0e-11;

void matrix_dm_constraint_weights(const TimingModel& model,
                                  const std::vector<ToaInput>& toas,
                                  const std::vector<ToaCache>& caches,
                                  const std::vector<double>& dm_mjd,
                                  const std::vector<double>& cm_mjd,
                                  std::vector<double>& dm_weights,
                                  std::vector<double>& cm_weights)
{
    const std::size_t n_dm = dm_mjd.size();
    const std::size_t n_cm = cm_mjd.size();
    const std::size_t n_params = n_dm + n_cm;
    dm_weights.assign(n_dm, 0.0);
    cm_weights.assign(n_cm, 0.0);
    if (n_params == 0) {
        return;
    }

    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    const bool start_sat =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 1;
    const bool start_bat =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 2;
    const bool finish_sat =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 1;
    const bool finish_bat =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 2;
    const long_double start = (start_sat || start_bat) ? start_param->value : 1.0e10L;
    const long_double finish = (finish_sat || finish_bat) ? finish_param->value : 0.0L;

    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const long_double sat = toas[i].site_arrival_time.days;
        const long_double bat =
            i < caches.size() ? caches[i].barycentric_arrival_time.days : sat;
        if (start_sat && sat < start - kStartFinishDelta) {
            continue;
        }
        if (finish_sat && sat > finish + kStartFinishDelta) {
            continue;
        }
        if (start_bat && bat < start - kStartFinishDelta) {
            continue;
        }
        if (finish_bat && bat > finish + kStartFinishDelta) {
            continue;
        }
        rows.push_back(i);
    }
    if (rows.empty()) {
        PHAMETRON_THROW(InvalidState, "autoDM: no TOAs in the fit/START-FINISH range");
    }
    if (rows.size() < n_params) {
        PHAMETRON_THROW(InvalidState,
                        "autoDM: number of grid parameters ({}) exceeds fit "
                        "TOAs ({})",
                        n_params,
                        rows.size());
    }

    // Long-double table epochs for ifunc_basis; match the reference's
    // double table arrays converted to long double.
    std::vector<long_double> dm_t(dm_mjd.begin(), dm_mjd.end());
    std::vector<long_double> cm_t(cm_mjd.begin(), cm_mjd.end());

    DesignMatrix design;
    design.data_rows = rows.size();
    design.residuals.assign(rows.size(), 0.0);
    design.errors.assign(rows.size(), 1.0);
    design.x_days.assign(rows.size(), 0.0);
    design.observation_indices = rows;
    for (std::size_t j = 0; j < n_params; ++j) {
        FitColumn column;
        column.parameter_name = "AUTODM";
        column.element = static_cast<int>(j);
        column.values.assign(rows.size(), 0.0);
        design.columns.push_back(std::move(column));
    }

    for (std::size_t r = 0; r < rows.size(); ++r) {
        const std::size_t i = rows[r];
        const ToaInput& toa = toas[i];
        const long_double sat_ld = toa.site_arrival_time.days;
        const double sig = toa.toa_uncertainty_us * 1.0e-6;
        const double freq_ssb = i < caches.size() ? caches[i].freq_ssb_hz : 0.0;
        const double freq_mhz = freq_ssb / 1.0e6;
        const double dmf = freq_mhz != 0.0 ? 1.0 / (kDmConst * freq_mhz * freq_mhz) : 0.0;
        // Reference matrixDMConstraintWeights multiplies dmf outside
        // getParamDeriv, and t2FitFunc_dmmodelDM already includes dmf — the
        // double-dmf quirk is preserved for weight parity.
        for (std::size_t k = 0; k < n_dm; ++k) {
            design.columns[k].values[r] =
                dmf * (dmf * ifunc_basis(dm_t, sat_ld, n_dm, k)) / sig;
        }
        for (std::size_t k = 0; k < n_cm; ++k) {
            design.columns[n_dm + k].values[r] = ifunc_basis(cm_t, sat_ld, n_cm, k) / sig;
        }
    }

    const FitSolution solution = solve_least_squares_svd(design, false);
    double sum_dm = 0.0;
    double sum_cm = 0.0;
    for (std::size_t k = 0; k < n_params; ++k) {
        if (solution.covariance.size() < n_params * n_params) {
            break;
        }
        const double diag = solution.covariance[k * n_params + k];
        const double weight = diag > 0.0 ? 1.0 / diag : 0.0;
        if (k < n_dm) {
            dm_weights[k] = weight;
            sum_dm += weight;
        } else {
            cm_weights[k - n_dm] = weight;
            sum_cm += weight;
        }
    }
    if (sum_dm > 0.0) {
        for (double& w : dm_weights) {
            w /= sum_dm;
        }
    }
    if (sum_cm > 0.0) {
        for (double& w : cm_weights) {
            w /= sum_cm;
        }
    }
}

std::vector<double>
build_grid(double start, double end, double step, double first_sat, double last_sat)
{
    const double psr_start = first_sat - step / 2.0;
    const double psr_end = last_sat + step / 2.0;
    std::vector<double> grid;
    if (step <= 0.0) {
        return grid;
    }
    for (double mjd = start; mjd <= end; mjd += step) {
        if (mjd > psr_start && mjd < psr_end) {
            grid.push_back(mjd);
        }
    }
    return grid;
}

/// Reference autosetDMCM pruning loop: remove epochs whose weight equals the
/// current minimum when it falls below `threshold`; consecutive minimum
/// epochs keep the reference's bb bookkeeping quirk.
bool prune_grid(std::vector<double>& grid,
                const std::vector<double>& weights,
                double threshold)
{
    if (grid.empty() || weights.size() != grid.size()) {
        return false;
    }
    const double min_weight = *std::min_element(weights.begin(), weights.end());
    if (!(min_weight < threshold)) {
        return false;
    }
    std::size_t out = 0;
    bool bb = false;
    for (std::size_t j = 0; j < grid.size(); ++j) {
        grid[out] = grid[j];
        if (weights[j] > min_weight) {
            ++out;
            bb = false;
        } else {
            if (bb) {
                ++out;
            }
            bb = true;
        }
    }
    grid.resize(std::min(out, grid.size()));
    return true;
}

} // namespace

void configure_auto_dm(TimingModel& model,
                       const std::vector<ToaInput>& toas,
                       const std::vector<ToaCache>& caches,
                       double dm_dt,
                       double cm_dt,
                       int mode)
{
    if (toas.empty()) {
        PHAMETRON_THROW(InvalidState, "autoDM: no TOAs");
    }
    if (!(dm_dt > 0.0) || !(cm_dt > 0.0)) {
        PHAMETRON_THROW(ParFileError, "autoDM: -dt/-DMdt/-CMdt must be positive");
    }
    if (mode != 1 && mode != 2) {
        PHAMETRON_THROW(ParFileError, "autoDM: mode must be 1 or 2");
    }
    double first = static_cast<double>(toas[0].site_arrival_time.days);
    double last = first;
    for (const ToaInput& toa : toas) {
        const double sat = static_cast<double>(toa.site_arrival_time.days);
        first = std::min(first, sat);
        last = std::max(last, sat);
    }
    double start = first;
    double end = last;
    const double len = end - start;
    if (mode == 1) {
        const double centre = start + len / 2.0;
        double adjusted_len = len;
        const double frac = adjusted_len / dm_dt
                            - static_cast<double>(static_cast<int>(adjusted_len / dm_dt));
        if (frac > 0.5) {
            adjusted_len += 1.0 - frac;
        } else {
            adjusted_len -= frac;
        }
        start = centre - adjusted_len / 2.0;
        end = centre + adjusted_len / 2.0;
    } else {
        const double ndm = std::floor(len / dm_dt + 0.5);
        const double ncm = std::floor(len / cm_dt + 0.5);
        if (ndm <= 0.0 || ncm <= 0.0) {
            PHAMETRON_THROW(ParFileError, "autoDM: grid spacing exceeds the data span");
        }
        dm_dt = len / ndm;
        cm_dt = len / ncm;
    }

    // Reference order: build/prune CM with no DM table, then build/prune DM
    // with both tables, then prune CM again.
    std::vector<double> cm_grid = build_grid(start, end, cm_dt, first, last);
    std::vector<double> dm_grid;
    std::vector<double> dm_weights;
    std::vector<double> cm_weights;

    for (int iteration = 0; iteration < 10000 && !cm_grid.empty(); ++iteration) {
        matrix_dm_constraint_weights(model,
                                     toas,
                                     caches,
                                     dm_grid,
                                     cm_grid,
                                     dm_weights,
                                     cm_weights);
        const double threshold = 0.05 / static_cast<double>(cm_grid.size());
        if (!prune_grid(cm_grid, cm_weights, threshold)) {
            break;
        }
    }

    dm_grid = build_grid(start, end, dm_dt, first, last);
    for (int iteration = 0; iteration < 10000 && !dm_grid.empty(); ++iteration) {
        matrix_dm_constraint_weights(model,
                                     toas,
                                     caches,
                                     dm_grid,
                                     cm_grid,
                                     dm_weights,
                                     cm_weights);
        const double threshold = 0.01 / static_cast<double>(dm_grid.size());
        if (!prune_grid(dm_grid, dm_weights, threshold)) {
            break;
        }
    }
    for (int iteration = 0; iteration < 10000 && !cm_grid.empty(); ++iteration) {
        matrix_dm_constraint_weights(model,
                                     toas,
                                     caches,
                                     dm_grid,
                                     cm_grid,
                                     dm_weights,
                                     cm_weights);
        const double threshold = 0.05 / static_cast<double>(cm_grid.size());
        if (!prune_grid(cm_grid, cm_weights, threshold)) {
            break;
        }
    }

    DmoffsState& table = model.dmoffs_table();
    table.dm_mjd.assign(dm_grid.begin(), dm_grid.end());
    table.cm_mjd.assign(cm_grid.begin(), cm_grid.end());
    table.dm.assign(dm_grid.size(), 0.0L);
    table.cm.assign(cm_grid.size(), 0.0L);
    table.e_dm.assign(dm_grid.size(), 0.0L);
    table.e_cm.assign(cm_grid.size(), 0.0L);
    table.dm_weights.resize(dm_grid.size());
    table.cm_weights.resize(cm_grid.size());
    for (std::size_t i = 0; i < dm_grid.size(); ++i) {
        table.dm_weights[i] = i < dm_weights.size() ? dm_weights[i] : 0.0;
    }
    for (std::size_t i = 0; i < cm_grid.size(); ++i) {
        table.cm_weights[i] = i < cm_weights.size() ? cm_weights[i] : 0.0;
    }

    ParameterValue dmmodel;
    if (const ParameterValue* existing = model.find_parameter("DMMODEL");
        existing != nullptr) {
        dmmodel = *existing;
    }
    dmmodel.name = "DMMODEL";
    dmmodel.value = 2.0L;
    dmmodel.text = "DM";
    dmmodel.is_set = true;
    dmmodel.is_fitted = true;
    dmmodel.fit_flag = 1;
    model.set_parameter(std::move(dmmodel));

    PulsarParConfig& cfg = model.config();
    cfg.weighted_fit = true;
    cfg.constrain_auto = false;
    cfg.constrain_dmmodel_mean = true;
    cfg.dmmodel_constraints.clear();
    cfg.dmmodel_constraints.push_back({ DmmodelConstraintRow::Kind::MeanDm, 0 });
    cfg.dmmodel_constraints.push_back({ DmmodelConstraintRow::Kind::Cw, 0 });
    cfg.dmmodel_constraints.push_back({ DmmodelConstraintRow::Kind::Cw, 1 });
    cfg.dmmodel_constraints.push_back({ DmmodelConstraintRow::Kind::Cw, 2 });
    cfg.ifunc_constraints.clear();
    cfg.qifunc_p_constraints.clear();
    cfg.qifunc_c_constraints.clear();
    cfg.ne_sw_ifunc_constraints.clear();
    cfg.parameter_priors.clear();
    cfg.ifunc_cov_files.clear();
    cfg.constraint_order.clear();
    cfg.constrain_tel_dx = false;
    cfg.constrain_tel_dy = false;
    cfg.constrain_tel_dz = false;

    PHAMETRON_LOG_INFO("fit",
                       "autoDM: grid dm_dt={} cm_dt={} -> nDM={} nCM={}",
                       dm_dt,
                       cm_dt,
                       dm_grid.size(),
                       cm_grid.size());
}

} // namespace phametron
