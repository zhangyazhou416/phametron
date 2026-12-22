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

long_double reference_phase_cycles(const TimingModel&           model,
                                   ReferencePolicy              policy,
                                   const std::vector<ToaInput>& toas,
                                   const std::vector<ToaCache>& caches) {
    if (policy == ReferencePolicy::Tzr) {
        const ParameterValue* tzrmjd = model.find_parameter("TZRMJD");
        if (tzrmjd == nullptr || !tzrmjd->is_set) {
            PHAMETRON_THROW(ParFileError,
                            "REFPHS TZR requires TZRMJD in the .par file");
        }
        // A synthetic TZR observation: TEMPO2 appends it to the TOA list and
        // subtracts its residual afterwards — net effect is a reference phase
        // at (TZRMJD, TZRSITE, TZRFREQ). Phametron evaluates the model phase
        // at that point directly (same numbers, no spare slot in the list).
        const std::string tzr_site = [&model]() {
            const ParameterValue* site = model.find_parameter("TZRSITE");
            return (site != nullptr && site->is_set) ? site->text : std::string("@");
        }();
        const double tzr_freq = [&model]() {
            const ParameterValue* freq = model.find_parameter("TZRFRQ");
            return (freq != nullptr && freq->is_set)
                       ? static_cast<double>(freq->value)
                       : 0.0; // TZRFRQ unset: only matters for dispersion (M2)
        }();
        return model.phase_at(Mjd(tzrmjd->value), tzr_site, tzr_freq);
    }

    // MEAN policy: fractional part of the first non-deleted observation's
    // model phase (TEMPO2: phas1 = fortran_mod(phase5[first], 1.0)).
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        return caches[i].model_phase_cycles -
               static_cast<long double>(static_cast<long long>(caches[i].model_phase_cycles));
        // Note: static_cast<long long> truncates toward zero, matching
        // fortran_mod's fractional part for negative phases too — TEMPO2
        // defines the MEAN reference through the same truncation.
    }
    PHAMETRON_THROW(InvalidState,
                    "every TOA is deleted; MEAN reference phase undefined");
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
