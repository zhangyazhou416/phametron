// Phase reference policies (TZR / MEAN) and their parameter descriptors.
// Conventions replicate TEMPO2 bit-for-bit — see phase_reference.hpp for the
// full explanation of both policies and the folding rule.

#include "phametron/model/phase_reference.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>
#include <cstdlib>

namespace phametron {

ReferencePolicy parse_reference_policy(const std::string& text, int line_number)
{
    const std::string upper = normalize_param_name(text);
    if (upper == "MEAN") {
        return ReferencePolicy::Mean;
    }
    if (upper == "TZR") {
        return ReferencePolicy::Tzr;
    }
    PHAMETRON_THROW(ParFileError,
                    "unknown REFSUB/REFPHS '{}' at line {} (expected MEAN or TZR)",
                    text,
                    line_number);
}

long long round_half_away(long_double x)
{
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

long_double fold_phase_cycles(long_double phase_cycles)
{
    return phase_cycles - static_cast<long double>(round_half_away(phase_cycles));
}

long_double fractional_part_cycles(long_double phase_cycles)
{
    return phase_cycles - static_cast<long double>(static_cast<long long>(phase_cycles));
}

/// TEMPO2 formResiduals.C:2135-2155 IPERHARM harmonic wrap of one phase.
/// Done in-place on the long-double phase with the reference's double
/// phaseTMP loop variable (including its int-truncation fortran_mod).
static long_double apply_iperharm_phase(const TimingModel& model,
                                        long_double phase_cycles)
{
    const ParameterValue* iperharm = model.find_parameter("IPERHARM");
    if (iperharm == nullptr || !iperharm->is_set || iperharm->value == 0.0L) {
        return phase_cycles;
    }
    long_double phase = phase_cycles;
    double phase_tmp =
        static_cast<double>(phase - static_cast<long double>(static_cast<int>(phase)));
    const long_double inv = 1.0 / iperharm->value;
    const long_double half_inv = (1.0 / 2.0) / iperharm->value;
    if (phase_tmp >= half_inv) {
        while (phase_tmp >= half_inv) {
            phase -= inv;
            phase_tmp = static_cast<double>(static_cast<long_double>(phase_tmp) - inv);
        }
    } else if (phase_tmp < -half_inv) {
        while (phase_tmp < -half_inv) {
            phase += inv;
            phase_tmp = static_cast<double>(static_cast<long_double>(phase_tmp) + inv);
        }
    }
    return phase;
}

void form_residuals_cycles(ReferencePolicy policy,
                           long_double tzr_phase_cycles,
                           const TimingModel& model,
                           const std::vector<ToaInput>& toas,
                           std::vector<ToaCache>& caches)
{
    // TEMPO2 formResiduals.C:2112-2155 — per-TOA -radd/-padd phase flags
    // and IPERHARM harmonic wrapping, applied to phase5 BEFORE the phas1
    // reference phase is selected.
    {
        const long_double f0 = model.numeric_or("F0", 0.0L);
        for (std::size_t i = 0; i < toas.size(); ++i) {
            for (const ToaFlag& flag : toas[i].flags) {
                if (flag.name == "radd") {
                    const long_double extra = static_cast<long_double>(
                        std::strtold(flag.value.c_str(), nullptr));
                    caches[i].model_phase_cycles += extra * f0;
                } else if (flag.name == "padd") {
                    const long_double extra = static_cast<long_double>(
                        std::strtold(flag.value.c_str(), nullptr));
                    caches[i].model_phase_cycles += extra;
                }
            }
            caches[i].model_phase_cycles =
                apply_iperharm_phase(model, caches[i].model_phase_cycles);
        }
    }

    // Step 1 — phas1: fractional part of the first non-deleted TOA's phase.
    // TEMPO2 computes this in BOTH policies (formResiduals.C, two-pass loop).
    // The scan applies the START/FINISH range filter (fit flag 1 = SAT,
    // 2 = BAT; START_FINISH_DELTA = 1e-11 d) — with START/FINISH set, phas1
    // comes from the first IN-RANGE TOA, shifting the fold reference by
    // whole pulses relative to the global-first choice.
    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    const bool start_sat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 1;
    const bool start_bat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 2;
    const bool finish_sat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 1;
    const bool finish_bat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 2;
    const long_double start_given =
        (start_sat_set || start_bat_set) ? start_param->value : 0.0L;
    const long_double finish_given =
        (finish_sat_set || finish_bat_set) ? finish_param->value : 0.0L;
    constexpr long_double kStartFinishDelta = 1.0e-11L;

    bool have_first = false;
    long_double first_phase = 0;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (!toas[i].is_deleted) {
            if (start_sat_set
                && toas[i].site_arrival_time.days < start_given - kStartFinishDelta) {
                continue;
            }
            if (finish_sat_set
                && toas[i].site_arrival_time.days > finish_given + kStartFinishDelta) {
                continue;
            }
            if (start_bat_set
                && caches[i].barycentric_arrival_time.days
                       < start_given - kStartFinishDelta) {
                continue;
            }
            if (finish_bat_set
                && caches[i].barycentric_arrival_time.days
                       > finish_given + kStartFinishDelta) {
                continue;
            }
            first_phase = caches[i].model_phase_cycles;
            have_first = true;
            break;
        }
    }
    if (!have_first) {
        PHAMETRON_THROW(InvalidState, "every TOA is deleted; reference phase undefined");
    }
    const long_double phas1 = fractional_part_cycles(first_phase);

    // Step 2 — per-observation fold.
    std::vector<long_double> phase_after_sub(toas.size(), 0.0L);
    for (std::size_t i = 0; i < toas.size(); ++i) {
        phase_after_sub[i] = caches[i].model_phase_cycles - phas1;
        caches[i].residual_cycles = fold_phase_cycles(phase_after_sub[i]);
    }
    std::vector<long long> ntrk_at(toas.size(), 0);

    // TEMPO2 formResiduals.C:2225-2347 — TRACK pulse-number tracking runs
    // while the folded residual is formed (before TZR shift and /F0). All
    // state below is per formResiduals pass, updated for every TOA including
    // deleted ones exactly as in the reference loop.
    {
        const ParameterValue* track = model.find_parameter("TRACK");
        const long_double track_value = track != nullptr ? track->value : 0.0L;
        const bool track_set = track != nullptr && track->is_set;
        const bool mode_pos = track_set && track_value > 0.0L;
        const bool mode_grad = static_cast<double>(track_value) == -1.0;
        const bool mode_pn = static_cast<double>(track_value) == -2.0;
        if (mode_pos || mode_grad || mode_pn) {
            long_double last_residual = 0.0L;
            long_double prior_residual = 0.0L;
            long_double last_bat = 0.0L;
            long_double prior_bat = 0.0L;
            long_double dt00 = 0.0L;
            long_double ct00 = 0.0L;
            int dtm1s = 0;
            int time = 0;
            int ntrk = 0;
            long long pn0 = -1;
            long long pn_add = -1;
            const long_double f0 = model.numeric_or("F0", 0.0L);
            for (std::size_t i = 0; i < toas.size(); ++i) {
                long_double residual = caches[i].residual_cycles;
                const bool gotit = !toas[i].is_deleted;
                const long_double bbat = caches[i].barycentric_arrival_time.days;
                // TEMPO2 obsn.bat = bbat + shklovskii/86400 (the pipeline
                // folds the Shklovskii shift into barycentric_arrival_time).
                const long_double bat =
                    bbat
                    + static_cast<long_double>(caches[i].shklovskii_seconds) / 86400.0L;
                if (mode_pos && time == 1) {
                    residual += ntrk;
                    if (gotit) {
                        if (bbat - ct00 < 0.0L && std::fabs(bbat - ct00) > 1.0L
                            && i > 0) {
                            PHAMETRON_THROW(
                                InvalidState,
                                "Points must be in time order for tracking to work");
                        }
                        if (bbat - ct00 < std::fabs(track_value)) {
                            if (std::fabs(residual + 1.0L - dt00)
                                < std::fabs(residual - dt00)) {
                                residual += 1.0L;
                                ntrk += 1;
                            } else if (std::fabs(residual - 1.0L - dt00)
                                       < std::fabs(residual - dt00)) {
                                residual -= 1.0L;
                                ntrk -= 1;
                            }
                        }
                    }
                }
                if (mode_grad) {
                    if (dtm1s > 1 && std::fabs(bat - last_bat) > 1.0L
                        && std::fabs(last_bat - prior_bat) > 1.0L) {
                        const double m1 = static_cast<double>(
                            (last_residual - prior_residual) / (last_bat - prior_bat));
                        const double m2 = static_cast<double>((residual - last_residual)
                                                              / (bat - last_bat));
                        const double m3 = static_cast<double>(
                            (residual - 1.0L - last_residual) / (bat - last_bat));
                        const double m4 = static_cast<double>(
                            (residual + 1.0L - last_residual) / (bat - last_bat));
                        if (std::fabs(m1 - m2) < std::fabs(m1 - m3)
                            && std::fabs(m1 - m2) < std::fabs(m1 - m4)) {
                            // no adjustment
                        } else if (std::fabs(m1 - m3) < std::fabs(m1 - m2)
                                   && std::fabs(m1 - m3) < std::fabs(m1 - m4)) {
                            residual -= 1.0L;
                            ntrk -= 1;
                        } else if (std::fabs(m1 - m4) < std::fabs(m1 - m2)
                                   && std::fabs(m1 - m4) < std::fabs(m1 - m3)) {
                            residual += 1.0L;
                            ntrk += 1;
                        }
                    }
                }
                if (mode_pn) {
                    const int nf0 = static_cast<int>(f0);
                    const int ntpd =
                        static_cast<int>(bbat)
                        - static_cast<int>(caches[0].barycentric_arrival_time.days);
                    const int np = nf0 * ntpd;
                    const long_double phaseint = static_cast<double>(np) * 86400.0;
                    const long_double phase_rel = caches[i].model_phase_cycles - phas1;
                    const long double rounded =
                        static_cast<long_double>(round_half_away(phase_rel));
                    long long pn_new = static_cast<long long>(phaseint + rounded);
                    if (pn0 == -1) {
                        pn0 = pn_new;
                        pn_new = 0;
                    } else {
                        pn_new -= pn0;
                    }
                    for (const ToaFlag& flag : toas[i].flags) {
                        if (flag.name == "pnadd") {
                            long long pn_act =
                                std::strtoll(flag.value.c_str(), nullptr, 10);
                            pn_add += pn_act;
                        }
                    }
                    for (const ToaFlag& flag : toas[i].flags) {
                        if (flag.name == "pn") {
                            long long pn_act =
                                std::strtoll(flag.value.c_str(), nullptr, 10);
                            pn_act += pn_add;
                            const long long add_phase = pn_new - pn_act;
                            residual += static_cast<long_double>(add_phase);
                            ntrk = static_cast<int>(add_phase);
                        }
                    }
                }
                if (gotit) {
                    ++dtm1s;
                    dt00 = residual;
                    ct00 = bbat;
                }
                if (gotit && time == 0) {
                    time = 1;
                }
                caches[i].residual_cycles = residual;
                ntrk_at[i] = static_cast<long long>(ntrk);
                prior_residual = last_residual;
                prior_bat = last_bat;
                last_residual = residual;
                last_bat = bat;
            }
        }
    }

    // TEMPO2 formResiduals.C:2341 sets residualtn = residual/F0 at this
    // point (before phase jumps, TZR shift and mean removal). The pipeline
    // overwrites it with the TN-subtracted mean-centred value when any
    // TNsubtract* flag is active (formResiduals.C:2416-2472).
    const long_double f0_all = model.numeric_or("F0", 0.0L);
    for (std::size_t i = 0; i < toas.size(); ++i) {
        caches[i].residualtn_seconds = caches[i].residual_cycles / f0_all;
    }

    // TEMPO2 formResiduals.C:2356-2369: obsn.phase and obsn.pulseN use the
    // unfolded phase5 (after subtracting phas1) plus the integer F0 * ntpd
    // term, minus the tracking counter ntrk. Phase-jump dirs are subtracted
    // from pulseN in the pipeline's phase-jump block.
    {
        const int nf0 = static_cast<int>(f0_all);
        const long_double pepoch = model.numeric_or("PEPOCH", 0.0L);
        for (std::size_t i = 0; i < toas.size(); ++i) {
            const int ntpd = static_cast<int>(caches[i].barycentric_arrival_time.days)
                             - static_cast<int>(pepoch);
            const long_double phaseint = static_cast<double>(nf0 * ntpd) * 86400.0;
            caches[i].phase_cycles = phaseint + phase_after_sub[i];
            const long_double rounded =
                static_cast<long double>(round_half_away(phase_after_sub[i]));
            caches[i].pulse_number =
                static_cast<long long>(phaseint + rounded) - ntrk_at[i];
        }
    }

    // Step 3 — REFPHS TZR: subtract the folded residual of the synthetic TZR
    // observation. Deliberately NOT re-folded afterwards (TEMPO2 formResiduals.C
    // line ~2404: "SHIFT RESIDUALS BY ..."), so results may reach ±1 cycle.
    if (policy == ReferencePolicy::Tzr) {
        // The TZR phase is computed by the pipeline through the full delay
        // chain (its site semantics match a real observation — DEVIATIONS #5).
        // TEMPO2 appends the TZR observation to obsn[] before the phase loop,
        // so IPERHARM wraps its phase just like a real TOA.
        const long_double tzr_wrapped = apply_iperharm_phase(model, tzr_phase_cycles);
        const long_double tzr_residual = fold_phase_cycles(tzr_wrapped - phas1);

        for (std::size_t i = 0; i < toas.size(); ++i) {
            caches[i].residual_cycles -= tzr_residual;
        }
    }
    // Step 4 (seconds conversion) lives in the pipeline stage: /F0.
}

void register_phase_reference_descriptors(ParameterRegistry& registry)
{
    {
        ParameterDescriptor d;
        d.name = "TZRMJD";
        d.units = "MJD";
        d.description = "Epoch of zero pulse phase (reference observation time)";
        d.reference = "Hobbs, Edwards & Manchester 2006, Section 3.3";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TZRMJD";
            value.value = parse_number_strict(line.value_text, "TZRMJD value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "TZRFRQ";
        d.aliases = { "TZRFREQ" }; // TEMPO2 readParfile accepts both spellings
        d.units = "MHz";
        d.description = "Observing frequency of the TZR reference observation";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TZRFRQ";
            value.value = parse_number_strict(line.value_text, "TZRFRQ value");
            value.is_set = true;
            value.is_fitted = false;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "TZRSITE";
        d.kind = ParamKind::Text;
        d.description = "Observatory of the TZR reference observation ('@' = barycentre)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TZRSITE";
            value.text = line.value_text;
            value.is_set = true;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "REFPHS";
        d.kind = ParamKind::Config;
        d.description =
            "Reference phase policy: MEAN (first TOA) or TZR (TZRMJD synthetic obs)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().reference_policy =
                parse_reference_policy(line.value_text, line.line_number);
            model.config().refphs_text = line.value_text;
        };
        registry.add(std::move(d));
    }
}

} // namespace phametron
