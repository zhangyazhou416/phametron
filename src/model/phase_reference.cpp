// Phase reference policies (TZR / MEAN) and their parameter descriptors.
// Conventions replicate TEMPO2 bit-for-bit — see phase_reference.hpp for the
// full explanation of both policies and the folding rule.

#include "phametron/model/phase_reference.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

namespace phametron {

ReferencePolicy parse_reference_policy(const std::string& text, int line_number) {
    const std::string upper = normalize_param_name(text);
    if (upper == "MEAN") {
        return ReferencePolicy::Mean;
    }
    if (upper == "TZR") {
        return ReferencePolicy::Tzr;
    }
    PHAMETRON_THROW(ParFileError,
                    "unknown REFSUB/REFPHS '{}' at line {} (expected MEAN or TZR)",
                    text, line_number);
}

long long round_half_away(long_double x) {
    // TEMPO2 tempo2Util.C fortran_nlong: truncation of x+0.5 (x>0) or x-0.5
    // (x<0) toward zero. This is NOT std::llround (which rounds half *toward*
    // even... no — llround rounds half away from zero too, but the truncation
    // path differs at exactly-representable halves in edge long doubles).
    // Keep TEMPO2's arithmetic verbatim for bit-matching.
    if (x > 0.0L) {
        return static_cast<long long>(x + 0.5L);
    }
    return static_cast<long long>(x - 0.5L);
}

long_double fold_phase_cycles(long_double phase_cycles) {
    return phase_cycles - static_cast<long double>(round_half_away(phase_cycles));
}

long_double fractional_part_cycles(long_double phase_cycles) {
    return phase_cycles - static_cast<long double>(static_cast<long long>(phase_cycles));
}

void form_residuals_cycles(ReferencePolicy              policy,
                           long_double                  tzr_phase_cycles,
                           const TimingModel&           model,
                           const std::vector<ToaInput>& toas,
                           std::vector<ToaCache>&       caches) {
    // Step 1 — phas1: fractional part of the first non-deleted TOA's phase.
    // TEMPO2 computes this in BOTH policies (formResiduals.C, two-pass loop).
    // The scan applies the START/FINISH range filter (fit flag 1 = SAT,
    // 2 = BAT; START_FINISH_DELTA = 1e-11 d) — with START/FINISH set, phas1
    // comes from the first IN-RANGE TOA, shifting the fold reference by
    // whole pulses relative to the global-first choice.
    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    const bool start_sat_set = start_param != nullptr && start_param->is_set &&
                               start_param->fit_flag == 1;
    const bool start_bat_set = start_param != nullptr && start_param->is_set &&
                               start_param->fit_flag == 2;
    const bool finish_sat_set = finish_param != nullptr && finish_param->is_set &&
                                finish_param->fit_flag == 1;
    const bool finish_bat_set = finish_param != nullptr && finish_param->is_set &&
                                finish_param->fit_flag == 2;
    const long_double start_given =
        (start_sat_set || start_bat_set) ? start_param->value : 0.0L;
    const long_double finish_given =
        (finish_sat_set || finish_bat_set) ? finish_param->value : 0.0L;
    constexpr long_double kStartFinishDelta = 1.0e-11L;

    bool have_first = false;
    long_double first_phase = 0;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (!toas[i].is_deleted) {
            if (start_sat_set &&
                toas[i].site_arrival_time.days < start_given - kStartFinishDelta) {
                continue;
            }
            if (finish_sat_set &&
                toas[i].site_arrival_time.days > finish_given + kStartFinishDelta) {
                continue;
            }
            if (start_bat_set &&
                caches[i].barycentric_arrival_time.days < start_given - kStartFinishDelta) {
                continue;
            }
            if (finish_bat_set &&
                caches[i].barycentric_arrival_time.days > finish_given + kStartFinishDelta) {
                continue;
            }
            first_phase = caches[i].model_phase_cycles;
            have_first  = true;
            break;
        }
    }
    if (!have_first) {
        PHAMETRON_THROW(InvalidState,
                        "every TOA is deleted; reference phase undefined");
    }
    const long_double phas1 = fractional_part_cycles(first_phase);

    // Step 2 — per-observation fold.
    for (std::size_t i = 0; i < toas.size(); ++i) {
        caches[i].residual_cycles =
            fold_phase_cycles(caches[i].model_phase_cycles - phas1);
    }

    // Step 3 — REFPHS TZR: subtract the folded residual of the synthetic TZR
    // observation. Deliberately NOT re-folded afterwards (TEMPO2 formResiduals.C
    // line ~2404: "SHIFT RESIDUALS BY ..."), so results may reach ±1 cycle.
    if (policy == ReferencePolicy::Tzr) {
        // The TZR phase is computed by the pipeline through the full delay
        // chain (its site semantics match a real observation — DEVIATIONS #5).
        const long_double tzr_residual = fold_phase_cycles(tzr_phase_cycles - phas1);

        for (std::size_t i = 0; i < toas.size(); ++i) {
            caches[i].residual_cycles -= tzr_residual;
        }
    }
    // Step 4 (seconds conversion) lives in the pipeline stage: /F0.
}

void register_phase_reference_descriptors(ParameterRegistry& registry) {
    {
        ParameterDescriptor d;
        d.name        = "TZRMJD";
        d.units       = "MJD";
        d.description = "Epoch of zero pulse phase (reference observation time)";
        d.reference   = "Hobbs, Edwards & Manchester 2006, Section 3.3";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name        = "TZRMJD";
            value.value       = parse_number_strict(line.value_text, "TZRMJD value");
            value.is_set      = true;
            value.is_fitted   = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "TZRFRQ";
        d.aliases     = {"TZRFREQ"}; // TEMPO2 readParfile accepts both spellings
        d.units       = "MHz";
        d.description = "Observing frequency of the TZR reference observation";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name        = "TZRFRQ";
            value.value       = parse_number_strict(line.value_text, "TZRFRQ value");
            value.is_set      = true;
            value.is_fitted   = false;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "TZRSITE";
        d.kind        = ParamKind::Text;
        d.description = "Observatory of the TZR reference observation ('@' = barycentre)";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name  = "TZRSITE";
            value.text  = line.value_text;
            value.is_set = true;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "REFPHS";
        d.kind        = ParamKind::Config;
        d.description = "Reference phase policy: MEAN (first TOA) or TZR (TZRMJD synthetic obs)";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            model.config().reference_policy =
                parse_reference_policy(line.value_text, line.line_number);
            model.config().refphs_text = line.value_text;
        };
        registry.add(std::move(d));
    }
}

} // namespace phametron
