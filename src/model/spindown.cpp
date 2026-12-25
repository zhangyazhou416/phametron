// SpindownComponent: Taylor spin expansion F0..F12 referenced to PEPOCH.
// Conventions follow TEMPO2 formResiduals.C exactly (see spindown.hpp):
// phase += F_k * dt^(k+1) / (k+1)!, dt = (BAT - PEPOCH) * 86400 seconds.

#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

namespace phametron {

long_double spin_phase_cycles_naive(const std::vector<long_double>& frequencies,
                                    const std::vector<bool>& set_flags,
                                    Seconds delta_t)
{
    const std::size_t term_count = frequencies.size();
    long_double phase = 0;
    long_double dt_power = delta_t.value; // dt^(k+1) at iteration k
    long_double factorial = 1;            // (k+1)! at iteration k: 1, 2, 6, 24...

    for (std::size_t k = 0; k < term_count; ++k) {
        factorial *= static_cast<long_double>(k + 1);
        const bool term_is_set =
            set_flags.empty() ? true : (k < set_flags.size() && set_flags[k]);
        if (term_is_set) {
            // TEMPO2 formResiduals.C: F_k * dt^(k+1) / (k+1)!
            // (e.g. F2 term is F2*dt^3/6, F3 term is F3*dt^4/24).
            phase += frequencies[k] * dt_power / factorial;
        }
        dt_power *= delta_t.value;
    }
    return phase;
}

long_double
spin_phase_derivative_cycles_per_hz(const std::vector<long_double>& frequencies,
                                    const std::vector<bool>& set_flags,
                                    int k,
                                    Seconds delta_t)
{
    (void)frequencies;
    (void)set_flags;
    // d/dF_k [ F_k dt^(k+1) / (k+1)! ] = dt^(k+1) / (k+1)!  — analytic,
    // independent of the other terms; validated against central differences
    // in tests/unit/test_spindown.cpp.
    long_double derivative = delta_t.value;
    for (int i = 1; i <= k; ++i) {
        derivative *= delta_t.value / static_cast<long_double>(i + 1);
    }
    return derivative;
}

long_double spin_phase_cycles(const std::vector<long_double>& frequencies,
                              const std::vector<bool>& set_flags,
                              MJD bbat,
                              MJD pepoch,
                              long_double torb_seconds)
{
    // TEMPO2 formResiduals.C lines ~524-528, replicated line-for-line:
    //   deltaT = (bbat - pepoch)*86400.0 + torb;
    //   ftpd   = fct + torb/86400.0;
    const long_double f0 = frequencies.empty() ? 0.0L : frequencies[0];

    const long_double delta_t = (bbat.days - pepoch.days) * 86400.0L + torb_seconds;
    const long_double fct =
        bbat.days - static_cast<long double>(static_cast<long long>(bbat.days))
        - (pepoch.days - static_cast<long double>(static_cast<long long>(pepoch.days)));
    const long_double ftpd = fct + torb_seconds / 86400.0L;

    const int nf0 = static_cast<int>(f0);
    const int ntpd = static_cast<int>(bbat.days) - static_cast<int>(pepoch.days);
    const long_double ff0 = f0 - static_cast<long double>(nf0);

    // F0 term: precision-split integer/fractional product.
    long_double phase = (static_cast<long_double>(nf0) * ftpd
                         + static_cast<long_double>(ntpd) * ff0 + ftpd * ff0)
                        * 86400.0L;

    // Higher derivatives: F_k * dt^(k+1) / (k+1)! for set terms (k >= 1).
    // dt_power holds dt^(k+1): dt^2 at k=1, dt^3 at k=2, ...
    long_double dt_power = delta_t * delta_t;
    long_double factorial = 1; // (k+1)!
    for (std::size_t k = 1; k < frequencies.size() && k < kMaxFrequencyDerivatives; ++k) {
        factorial *= static_cast<long double>(k + 1);
        const bool term_is_set =
            set_flags.empty() ? true : (k < set_flags.size() && set_flags[k]);
        if (term_is_set) {
            phase += frequencies[k] * dt_power / factorial;
        }
        dt_power *= delta_t;
    }
    return phase;
}

long_double SpindownComponent::phase(const TimingContext& ctx) const
{
    const ParameterValue* pepoch = ctx.model.find_parameter("PEPOCH");
    if (pepoch == nullptr || !pepoch->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "PEPOCH is required for the spin expansion (TOA {})",
                        ctx.observation_index);
    }

    long_double phase = spin_phase_cycles(ctx.model.spin_frequencies(),
                                          ctx.model.spin_frequency_set(),
                                          ctx.cache.barycentric_arrival_time,
                                          MJD(pepoch->value),
                                          ctx.cache.binary_delay_seconds);

    // formResiduals.C:582-603: braking-index contribution to phase3. It is
    // active only when both BRAKE and F1 are set (paramSet[0]/[1]); the
    // fit-column derivative itself hardcodes bindex = 0 (design matrix).
    const ParameterValue* brake = ctx.model.find_parameter("BRAKE");
    const ParameterValue* f1 = ctx.model.find_parameter("F1");
    if (brake != nullptr && brake->is_set && f1 != nullptr && f1->is_set) {
        const long_double f0 = ctx.model.numeric_or("F0", 0.0L);
        const long_double delta_t =
            (ctx.cache.barycentric_arrival_time.days - pepoch->value) * 86400.0L
            + ctx.cache.binary_delay_seconds;
        const long_double arg3 = delta_t * delta_t * delta_t;
        const long_double arg4 = arg3 * delta_t;
        const long_double bindex = brake->value;
        const long_double F2brake = bindex * f1->value * f1->value / f0;
        const long_double F3brake =
            bindex * (2.0L * bindex - 1.0L) * f1->value * f1->value * f1->value / f0 / f0;
        phase += F2brake * arg3 / 6.0L + F3brake * arg4 / 24.0L;
    }

    // TEMPO2 formResiduals.C phaseJ (formResiduals.C:751-760): for each jump
    // matched to this TOA, phaseJ += jumpVal[k] * jumpScale[l] * F0 (cycles;
    // jumpVal is seconds). The sign convention: jumpVal enters phase5.
    const ParameterValue* f0_param = ctx.model.find_parameter("F0");
    const long_double f0 =
        (f0_param != nullptr && f0_param->is_set) ? f0_param->value : 0.0L;
    for (const auto& [jump_index, scale] : ctx.cache.jump_matches) {
        const ParameterValue* jump_val =
            ctx.model.find_parameter("JUMP" + std::to_string(jump_index + 1));
        if (jump_val != nullptr && jump_val->is_set) {
            phase += jump_val->value * static_cast<long_double>(scale) * f0;
        }
    }
    return phase;
}

} // namespace phametron
