// SpindownComponent: Taylor spin expansion F0..F12 referenced to PEPOCH.
// Conventions follow TEMPO2 formResiduals.C exactly (see spindown.hpp):
// phase += F_k * dt^(k+1) / (k+1)!, dt = (BAT - PEPOCH) * 86400 seconds.

#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

namespace phametron {

long_double spin_phase_cycles(const std::vector<long_double>& frequencies,
                              const std::vector<bool>&        set_flags,
                              Seconds                         delta_t) {
    const std::size_t term_count = frequencies.size();
    long_double       phase      = 0;
    long_double       dt_power   = delta_t.value; // dt^(k+1) at iteration k
    long_double       factorial  = 1;            // (k+1)! at iteration k: 1, 2, 6, 24...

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

long_double spin_phase_derivative_cycles_per_hz(const std::vector<long_double>& frequencies,
                                                const std::vector<bool>&        set_flags,
                                                int                             k,
                                                Seconds                         delta_t) {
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

long_double SpindownComponent::phase(const TimingContext& ctx) const {
    const ParameterValue* pepoch = ctx.model.find_parameter("PEPOCH");
    if (pepoch == nullptr || !pepoch->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "PEPOCH is required for the spin expansion (TOA {})",
                        ctx.observation_index);
    }

    const Seconds delta_t = (ctx.cache.barycentric_arrival_time - Mjd(pepoch->value));
    return spin_phase_cycles(ctx.model.spin_frequencies(),
                             ctx.model.spin_frequency_set(),
                             delta_t);
}

} // namespace phametron
