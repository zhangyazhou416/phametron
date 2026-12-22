#pragma once

// SpindownComponent — the first and simplest phase component: the Taylor
// expansion of the spin frequency, F0..F12, referenced to PEPOCH.
//
// TEMPO2 formResiduals.C (phase1/phase3 accumulation):
//     phase = F0*dt + F1/2*dt^2 + F2/6*dt^3 + ... + F12/13!*dt^13
//     dt    = (BAT - PEPOCH) * 86400   [seconds]
//
// Terms are only added for parameters that are actually set (paramSet==1 in
// TEMPO2); unset higher derivatives contribute nothing.
//
// Reference: Hobbs, Edwards & Manchester 2006, MNRAS 369, 655 (Section 2,
// spin-down expansion); Edwards et al. 2006, MNRAS 372, 1549, Eq. (35).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <vector>

namespace phametron {

/// Maximum number of spin-frequency derivatives supported.
/// TEMPO2: MAX_FREQ_DERIVATIVES (F0 -> F12).
inline constexpr int kMaxFrequencyDerivatives = 13;

/// Pure spin-phase kernel, separate from the component class so unit tests
/// and the TZR reference evaluation can call it without a full context.
///
///   phase_cycles = sum_{k=0..n-1} F_k * dt^(k+1) / (k+1)!
///
/// @param frequencies F0..Fk in Hz; only the first n entries are used
/// @param set_flags   which Fk are actually set (unset -> not accumulated);
///                    if empty, all entries of `frequencies` count
/// @param delta_t     seconds since PEPOCH (may be negative)
long_double spin_phase_cycles(const std::vector<long_double>& frequencies,
                              const std::vector<bool>&        set_flags,
                              Seconds                         delta_t);

/// Analytic phase derivative wrt F_k: dt^(k+1) / (k+1)! cycles per Hz.
/// Unit tests check this against a central-difference numeric derivative.
long_double spin_phase_derivative_cycles_per_hz(const std::vector<long_double>& frequencies,
                                                const std::vector<bool>&        set_flags,
                                                int                             k,
                                                Seconds                         delta_t);

/// The spin phase component. Owns the F0..F12 and PEPOCH parameter
/// descriptors (registered via parameter_registry()).
class SpindownComponent final : public PhaseComponent {
public:
    std::string_view name() const override { return "Spindown"; }

    /// Phase in cycles at the observation BAT, referenced to the model's
    /// PEPOCH. Unset Fk contribute nothing (TEMPO2 paramSet semantics).
    long_double phase(const TimingContext& ctx) const override;
};

} // namespace phametron
