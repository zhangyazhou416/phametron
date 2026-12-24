// TEMPO2 -epoch port — see update_epoch.hpp for the semantics table.
// Line-level fidelity matters here: the (int) truncation of the keyword
// epochs and the paramSet-gated F3 block are TEMPO2 behaviours, not bugs
// to "fix" (golden reproducibility of `tempo2 -epoch centre` runs).

#include "phametron/model/update_epoch.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/time.hpp"

#include <cctype>
#include <cmath>
#include <cstring>
#include <string>

namespace phametron {

MJD resolve_epoch_specification(const TimingModel& model,
                                const std::vector<ToaInput>& toas,
                                const std::string& specification)
{
    // START/FINISH range filter (updateEpoch.C START_FINISH_DELTA = 1e-11 d).
    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    const bool start_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag > 0;
    const bool finish_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag > 0;
    constexpr long_double kStartFinishDelta = 1.0e-11L;

    // Case-insensitive keyword test (TEMPO2 strcasecmp).
    auto equals_keyword = [&specification](const char* keyword) {
        if (specification.size() != std::strlen(keyword)) {
            return false;
        }
        for (std::size_t i = 0; i < specification.size(); ++i) {
            if (std::tolower(static_cast<unsigned char>(specification[i]))
                != std::tolower(static_cast<unsigned char>(keyword[i]))) {
                return false;
            }
        }
        return true;
    };

    if (!equals_keyword("centre") && !equals_keyword("center") && !equals_keyword("left")
        && !equals_keyword("right")) {
        // Explicit MJD — TEMPO2 parse_longdouble, no truncation.
        try {
            std::size_t consumed = 0;
            const long_double value = std::stold(specification, &consumed);
            if (consumed != specification.size()) {
                throw std::invalid_argument("trailing characters");
            }
            return MJD{ value };
        } catch (const std::exception&) {
            PHAMETRON_THROW(ParFileError,
                            "-epoch: '{}' is not centre/center/left/right "
                            "or a numeric MJD",
                            specification);
        }
    }

    // Keyword forms scan the (non-deleted) TOA SATs. TEMPO2 casts the
    // result to int — i.e. the keyword epochs land on whole-day MJDs.
    bool earliest_set = false;
    bool latest_set = false;
    long_double earliest = 0;
    long_double latest = 0;
    for (const ToaInput& toa : toas) {
        if (toa.is_deleted) {
            continue;
        }
        if (start_set
            && toa.site_arrival_time.days < start_param->value - kStartFinishDelta) {
            continue;
        }
        if (finish_set
            && toa.site_arrival_time.days > finish_param->value + kStartFinishDelta) {
            continue;
        }
        if (!earliest_set || toa.site_arrival_time.days < earliest) {
            earliest = toa.site_arrival_time.days;
            earliest_set = true;
        }
        if (!latest_set || toa.site_arrival_time.days > latest) {
            latest = toa.site_arrival_time.days;
            latest_set = true;
        }
    }
    if (!earliest_set) {
        PHAMETRON_THROW(InvalidState, "-epoch: no TOAs to centre on");
    }

    long_double epoch_days = 0;
    if (equals_keyword("centre") || equals_keyword("center")) {
        epoch_days = std::floor((earliest + latest) / 2.0L);
    } else if (equals_keyword("left")) {
        epoch_days = std::floor(earliest);
    } else {
        epoch_days = std::floor(latest);
    }
    return MJD{ epoch_days };
}

namespace {

/// Read a numeric parameter value, 0 when unset (TEMPO2 reads val[]
/// unconditionally; unset slots are zero-initialised there).
long_double value_of(const TimingModel& model, const char* name)
{
    return model.numeric_or(name, 0.0L);
}

/// Overwrite value + prefit snapshot; `mark_set` mirrors TEMPO2's choice:
/// PEPOCH keeps paramSet (it was set already), POSEPOCH/DMEPOCH get their
/// value overwritten while paramSet stays untouched.
void set_numeric(TimingModel& model,
                 const char* name,
                 long_double new_value,
                 bool mark_set)
{
    if (ParameterValue* parameter = model.find_parameter(name)) {
        parameter->value = new_value;
        parameter->prefit_value = new_value;
        if (mark_set) {
            parameter->is_set = true;
        }
    }
}

} // namespace

void update_epoch(TimingModel& model, MJD new_epoch)
{
    const long_double n_mjd = new_epoch.days;

    // --- spin expansion (dt in days) -----------------------------------------
    const long_double pepoch = value_of(model, "PEPOCH");
    const long_double dt = (n_mjd - pepoch) * kSecondsPerDay;

    const long_double f0 = value_of(model, "F0");
    const long_double f1 = value_of(model, "F1");
    const long_double f2 = value_of(model, "F2");
    const long_double f3 = value_of(model, "F3");

    set_numeric(model, "F0", f0 + f1 * dt + 0.5L * f2 * dt * dt, false);
    set_numeric(model, "F1", f1 + f2 * dt, false);
    // TEMPO2 gates the whole F3 block on paramSet[F3].
    if (const ParameterValue* f3p = model.find_parameter("F3");
        f3p != nullptr && f3p->is_set) {
        set_numeric(model, "F0", value_of(model, "F0") + f3 * dt * dt * dt / 6.0L, false);
        set_numeric(model, "F1", value_of(model, "F1") + 0.5L * f3 * dt * dt, false);
        set_numeric(model, "F2", f2 + f3 * dt, false);
    }
    // prefit snapshots for the shifted spin terms (TEMPO2 sets F0/F1 only;
    // stale F2/F3 snapshots are reporting-only, we snapshot all four).
    for (const char* name : { "F0", "F1", "F2", "F3" }) {
        if (ParameterValue* parameter = model.find_parameter(name)) {
            parameter->prefit_value = parameter->value;
        }
    }
    set_numeric(model, "PEPOCH", n_mjd, true);

    // --- astrometry (dt in Julian years) --------------------------------------
    const long_double dt_yr = (n_mjd - value_of(model, "POSEPOCH")) / 365.25L;
    const long_double raj = value_of(model, "RAJ");
    const long_double decj = value_of(model, "DECJ");
    // M_PI (double) matches TEMPO2's own constant here — deliberately not
    // a long_double pi, golden fidelity of `-epoch` runs over elegance.
    const long_double mas_to_rad = 1.0L / 1000.0L * (M_PI / 180.0L) / 60.0L / 60.0L;

    if (const ParameterValue* pmra = model.find_parameter("PMRA");
        pmra != nullptr && pmra->is_set) {
        set_numeric(model,
                    "RAJ",
                    raj + value_of(model, "PMRA") / std::cos(decj) * mas_to_rad * dt_yr,
                    false);
    }
    // TEMPO2's PMRA2/PMDEC2 terms carry dt^2/2 (updateEpoch.C) — port as-is.
    if (const ParameterValue* pmra2 = model.find_parameter("PMRA2");
        pmra2 != nullptr && pmra2->is_set) {
        set_numeric(model,
                    "RAJ",
                    value_of(model, "RAJ")
                        + value_of(model, "PMRA2") / std::cos(decj) * mas_to_rad * dt_yr
                              * dt_yr / 2.0L,
                    false);
    }
    if (const ParameterValue* pmdec = model.find_parameter("PMDEC");
        pmdec != nullptr && pmdec->is_set) {
        set_numeric(model,
                    "DECJ",
                    decj + value_of(model, "PMDEC") * mas_to_rad * dt_yr,
                    false);
    }
    if (const ParameterValue* pmdec2 = model.find_parameter("PMDEC2");
        pmdec2 != nullptr && pmdec2->is_set) {
        set_numeric(model,
                    "DECJ",
                    value_of(model, "DECJ")
                        + value_of(model, "PMDEC2") * mas_to_rad * dt_yr * dt_yr / 2.0L,
                    false);
    }
    // Value overwritten even when POSEPOCH was never set (TEMPO2 val/prefit
    // write without paramSet — the astrometry chain keeps defaulting to
    // PEPOCH through its own paramSet check).
    set_numeric(model, "POSEPOCH", n_mjd, false);

    // --- dispersion (dt in Julian years) ---------------------------------------
    const long_double dt_dm_yr = (n_mjd - value_of(model, "DMEPOCH")) / 365.25L;
    const long_double dm = value_of(model, "DM");
    const long_double dm1 = value_of(model, "DM1");
    const long_double dm2 = value_of(model, "DM2");
    set_numeric(model,
                "DM",
                dm + dm1 * dt_dm_yr + 0.5L * dm2 * dt_dm_yr * dt_dm_yr,
                false);
    set_numeric(model, "DMEPOCH", n_mjd, false);

    // Binary block: TEMPO2 updateEpoch.C gates it on `&& 0 == 1` — dead
    // code, T0/TASC are NOT re-based. Nothing to do here.
}

} // namespace phametron
